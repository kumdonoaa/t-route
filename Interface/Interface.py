import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd
import logging
import pathlib
import time
from collections import defaultdict
import yaml

# Setup system paths so Python can locate the modules
#OLD: sys.path.append(os.path.abspath("../../src/troute-nwm/src"))
#OLD: from nwm_routing.bmi_troute import BmiTroute
# Setup system paths so Python can locate the modules: src/ (bmi_troute.py,
# troute_model.py) and src/troute-nwm/src (nwm_routing, which troute_model imports),
# taken from this file's place in the repository rather than from the working directory.
_REPO = Path(__file__).resolve().parents[1]
for _path in (_REPO / "src", _REPO / "src" / "troute-nwm" / "src"):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))

from bmi_troute import bmi_troute
from troute import nhd_io
from tx_fast_hydrology.bmi_KF import bmi_kf
from tx_fast_hydrology.muskingum import Muskingum, ModelCollection
from tx_fast_hydrology.nutils import _aqat_par

LOG = logging.getLogger("")


# ---------------------------------------------------------------------------
# Gage subnetworks: t-route network -> KF model collection
#   build_gage_subnetworks       t-route network          -> subnetwork dict
#   then, by the Interface argument model_collection_from (see below):
#     model_collection_from_gage_subnetworks  subnetwork dict -> ModelCollection
#     build_gage_subnetworks_1dnp + model_collection_from_1dnp
#                                  subnetwork dict -> packed 1-D int64 array -> ModelCollection
# Kept here so neither t-route nor tx_fast_hydrology needs KF-coupling code.
# ---------------------------------------------------------------------------
def build_gage_subnetworks(network, data_assimilation_parameters, usgs_df=None):
    """
    Partition the routing network into gage-anchored subnetworks, broken at reservoirs
    (rules of gage_subnetworks_v8.py). Enabled by
    compute_parameters.data_assimilation_parameters.gage_subnetworks. The partition depends only on
    network topology and gage locations, so it is built once per simulation.

    Rules
      R0  Reservoir nodes are never part of a subnetwork: segments inside a lake (keys of
          network.waterbody_connections) or collapsed lake nodes (its values, when
          break_network_at_waterbodies is True).
      R1  Reservoir nodes are removed; no traversal crosses a reservoir.
      R2  From every gage, all downstream segments to the piece outlet.
      U   Above each uppermost gage, segments up to n_up junctions.
      R3  Ungaged tributaries joining a gage path: up to k_trib junctions.
      R4  Other inflows of the reservoir a path drains into: ungaged -> R3, gaged -> E1.
      E1  A tributary that holds a gage is handled from its own gages.
      E2  Ungaged tributaries joining between two gages: up to k_trib junctions.
          U, R3, R4 and E2 keep a branch whole when it reaches its headwater first.
      M   Per-gage sets are merged when they share a segment or drain into the same reservoir.

   Gage locations: network.link_gage_df, the same gage -> flowpath crosswalk streamflow DA uses
    (from the flowpath attributes by default, see streamflow_da.gage_crosswalk_source).
    observed_gages_only: keep only gages with at least one observation in usgs_df
    Returns {} when disabled, otherwise a dict with
      'subnetwork_of' {segment: subnetwork id (int, 1..N)}
      'reason'        {segment: rule that added it}
      'segments'      {subnetwork id: [segments]}
      'reaches'       {subnetwork id: [[segments], ...]}  reaches of network.reaches_by_tailwater, clipped
      'tailwater'     {subnetwork id: tailwater}
      'gages'         {subnetwork id: [gage ids]}
      'outlets'       {subnetwork id: [outlet segments]}
      'drains_into'   {subnetwork id: [reservoir nodes] or []  (empty = network outlet)}
      'reservoirs'    set of reservoir nodes excluded (R0)
      'summary'       pandas.DataFrame, one row per subnetwork

    Called once from Interface._initialize_models(), with t-route's network, DA parameters
    and usgs_df; model_collection_from_gage_subnetworks (or build_gage_subnetworks_1dnp +
    model_collection_from_1dnp) turns the result into the KF model collection.
    """
    gsn_parameters = (data_assimilation_parameters or {}).get("gage_subnetworks") or {}
    if not gsn_parameters.get("enabled", False):
        return {}
    start_time = time.time()
    n_up = gsn_parameters.get("n_up", 1)
    k_trib = gsn_parameters.get("k_trib", 1)

    connections = network.connections
    rconn = network.reverse_network
    wbody_conn = network.waterbody_connections or {}
    reaches_bytw = network.reaches_by_tailwater

    # ---------------- gage locations
    link_gage_df = network.link_gage_df
    gage_id = link_gage_df["gages"].to_dict() if not link_gage_df.empty else {}
    if gsn_parameters.get("observed_gages_only", False):
        observed = (set(usgs_df.index[usgs_df.notna().any(axis=1)])
                    if usgs_df is not None and not usgs_df.empty else set())
        gage_id = {s: g for s, g in gage_id.items() if s in observed}
    gage_id = {s: str(g) for s, g in gage_id.items()}
    if not gage_id:
        LOG.warning(
            "gage subnetworks: network.link_gage_df is empty; nothing to build. Map the gage column "
            "(columns: gages: \"gage\") or enable a DA option that reads the 'network' layer."
        )
    if not network.waterbody_parameters.get("break_network_at_waterbodies", False):
        LOG.warning(
            "gage subnetworks: break_network_at_waterbodies is False, so reservoirs are routed as "
            "channel segments and subnetworks are not broken at reservoirs."
        )

    # ---------------- reservoirs (R0)
    lake_nodes = set(wbody_conn.values())
    RES = {n for n in connections if n in wbody_conn or n in lake_nodes}
    dropped = [s for s in gage_id if s not in connections or s in RES]
    if dropped:
        LOG.warning(f"gage subnetworks: {len(dropped)} gage segment(s) not in the network or inside a "
                    f"reservoir were ignored: {dropped[:10]}")
    GAGE = {s for s in gage_id if s in connections and s not in RES}

    # ---------------- reservoir-free graph (R1)
    def ds_full(n):
        d = connections.get(n) or []
        return d[0] if len(d) else None

    def dn(n):
        d = ds_full(n)
        return None if (d is None or d in RES) else d

    def up(n):
        return [u for u in rconn.get(n, []) if u not in RES]

    # nodes with a gage at or upstream of them
    gaged_up = set()
    for g in GAGE:
        n = g
        while n is not None and n not in gaged_up:
            gaged_up.add(n)
            n = dn(n)

    # ---------------- branch limiter shared by U, R3, R4, E2
    def segment(x):
        chain_ = [x]
        while len(up(chain_[-1])) == 1:
            chain_.append(up(chain_[-1])[0])
        return chain_, up(chain_[-1])

    def keep_from(x, seen, k):
        kept, stack = set(), [(x, seen)]
        while stack:
            x, seen = stack.pop()
            chain_, above = segment(x)
            kept.update(chain_)                                 # headwater branch -> kept whole
            if above and seen + 1 < k:                          # ends at a junction we may cross
                stack.extend((a, seen + 1) for a in above)
        return kept

    def above_gage(g, k):                                       # U
        ups = up(g)
        if k == 0 or not ups:
            return set()
        if len(ups) == 1:
            return keep_from(ups[0], 0, k)
        return set().union(*(keep_from(a, 1, k) for a in ups)) if k > 1 else set()

    def trib(t):                                                # R3, R4, E2
        return {t} if k_trib == 0 else keep_from(t, 0, k_trib)

    # ---------------- union-find over gages (M)
    parent = {g: g for g in GAGE}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    RANK = {"gage": 6, "path": 5, "U above uppermost gage": 4, "E2 between gages": 3,
            "R3 side tributary": 2, "R4 reservoir inflow": 1}
    why, per_gage, owner, res_owner = {}, {}, {}, {}

    def tag(segs, reason, g):
        for s in segs:
            per_gage[g].add(s)
            o = owner.setdefault(s, g)
            if o != g:
                union(o, g)
            if RANK[reason] > RANK.get(why.get(s), 0):
                why[s] = reason

    # Each gage walks downstream only to the next gage (or to the piece outlet); the next gage
    # continues from there. Every segment is visited about once, so the cost is linear in network size.
    for g in sorted(GAGE):
        per_gage[g] = set()
        if not any(u in gaged_up for u in up(g)):              # uppermost gage -> U
            tag(above_gage(g, n_up), "U above uppermost gage", g)
        tag([g], "gage", g)

        stretch, s = [g], dn(g)                                 # R2: walk to next gage or outlet
        while s is not None and s not in GAGE:
            stretch.append(s)
            s = dn(s)
        next_gage = s                                           # None -> reached the piece outlet
        tag(stretch[1:], "path", g)
        if next_gage is not None:
            stretch.append(next_gage)                           # tributaries joining at the next gage
            union(g, next_gage)

        reason = "E2 between gages" if next_gage is not None else "R3 side tributary"
        for prev, s in zip(stretch[:-1], stretch[1:]):          # tributaries joining below g
            for t in up(s):
                if t == prev or t in gaged_up:                  # own path / E1
                    continue
                tag(trib(t), reason, g)

        if next_gage is None:
            end_ds = ds_full(stretch[-1])
            if end_ds in RES:                                   # R4: other inflows of that reservoir
                for t in rconn.get(end_ds, []):
                    if t == stretch[-1] or t in RES or t in gaged_up:
                        continue
                    tag(trib(t), "R4 reservoir inflow", g)
                o = res_owner.setdefault(end_ds, g)             # M: same reservoir -> same subnetwork
                if o != g:
                    union(o, g)

    groups = defaultdict(list)
    for g in GAGE:
        groups[find(g)].append(g)
    groups = sorted(groups.values(), key=lambda gs: -len(set().union(*(per_gage[g] for g in gs))))

    # ---------------- package results
    seg_tw = {s: tw for tw, reaches in reaches_bytw.items() for reach in reaches for s in reach}
    out = {k: {} for k in ("segments", "reaches", "tailwater", "gages", "outlets", "drains_into")}
    out["reservoirs"] = RES
    subnetwork_of = {}   

    rows = []
    for k, gs in enumerate(groups, 1):
        segs = set().union(*(per_gage[g] for g in gs))
        assert not segs & RES, "a reservoir node slipped into a gage subnetwork"
        outlets = sorted(s for s in segs if dn(s) not in segs)
        drains = sorted({ds_full(o) for o in outlets} & RES)
        clipped = []
        for tw in {seg_tw.get(s) for s in segs} - {None}:
            for reach in reaches_bytw[tw]:
                part = [s for s in reach if s in segs]
                if part:
                    clipped.append(part)
        for s in segs:
            subnetwork_of[s] = k
        out["segments"][k] = sorted(segs)
        out["reaches"][k] = clipped
        out["tailwater"][k] = seg_tw.get(outlets[0])
        out["gages"][k] = sorted(gage_id[g] for g in gs)
        out["outlets"][k] = outlets
        out["drains_into"][k] = drains
        rows.append(dict(subnetwork=k, n_segments=len(segs), n_reaches=len(clipped),
                         gages=", ".join(out["gages"][k]), outlets=";".join(map(str, outlets)),
                         drains_into=";".join(map(str, drains)) if drains else "network outlet",
                         tailwater=out["tailwater"][k]))
    out["summary"] = pd.DataFrame(rows)

    LOG.info(
        "built %d gage subnetworks (%d segments, %d reservoir nodes excluded) in %.3f seconds."
        % (len(out["segments"]), len(subnetwork_of), len(RES), time.time() - start_time)
    )
    '''
    #Only for verification
    output_file = gsn_parameters.get("output_file")
    if output_file:
        output_file = pathlib.Path(output_file)
        output_file.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({
            "segment": list(subnetwork_of),
            "subnetwork": list(subnetwork_of.values()),
            "reason": [why.get(s) for s in subnetwork_of],
        }).sort_values(["subnetwork", "segment"]).to_csv(output_file, index=False)
        out["summary"].to_csv(output_file.with_name(output_file.stem + "_summary.csv"), index=False)
    '''
    return out

# ---------------------------------------------------------------------------
# Gage subnetworks -> KF model collection, two equivalent paths (Interface argument
# `model_collection_from`, see Interface.__init__):
#
#   "gage_subnetworks" (default)  model_collection_from_gage_subnetworks
#                                 subnetwork dict -> ModelCollection, directly
#   "1dnp"                        build_gage_subnetworks_1dnp -> packed 1-D int64 array
#                                 -> model_collection_from_1dnp
#                                 (model_collection_info_from_1dnp) -> ModelCollection.
#                                 The flat array is the form to use if the subnetworks
#                                 ever come from t-route across a BMI.
#
# Both use the same helpers, so they build identical model collections:
#   _order_subnetwork     segments -> reach order (outlet first) and endnodes
#   _kf_model_dict        reach order, endnodes, reach values -> one model's dict
#   _muskingum_collection model dicts -> Muskingum models in a ModelCollection
# ---------------------------------------------------------------------------
def _order_subnetwork(segments, connections, name=""):
    """
    Order one subnetwork's segments for a tx_fast_hydrology model.

    segments     the subnetwork's segment IDs
    connections  t-route network.connections, {segment: [downstream segment]}
    Returns (order, endnodes):
      order     segment IDs, outlet first, then breadth-first upstream; position i
                is startnode i
      endnodes  for each position, the position of the segment it drains into inside
                the subnetwork; 0 when it drains to nothing inside it, so the outlet
                (position 0) points to itself, which is how tx_fast_hydrology marks
                the outlet (startnodes == endnodes). Any other outlet also points
                to position 0 (a warning names them).
    """
    segs = set(segments)

    # upstream neighbours inside this subnetwork
    upstream = {s: [] for s in segs}
    for s in segs:
        for d in connections.get(s, []):
            if d in segs:
                upstream[d].append(s)

    # order: outlet(s) first, then breadth-first upstream
    outlets = sorted(s for s in segs
                     if not any(d in segs for d in connections.get(s, [])))
    order, seen, queue = [], set(outlets), list(outlets)
    while queue:
        s = queue.pop(0)
        order.append(s)
        for u in sorted(upstream[s]):
            if u not in seen:
                seen.add(u)
                queue.append(u)
    order += sorted(segs - seen)          # safety: anything not reached

    local = {s: i for i, s in enumerate(order)}
    endnodes = []
    for s in order:
        ds = [d for d in connections.get(s, []) if d in segs]
        endnodes.append(local[ds[0]] if ds else 0)

    if len(outlets) > 1:
        LOG.warning(f"KF model {name}: {len(outlets)} outlets {outlets}; outlets other "
                    f"than {order[0]} point to it (endnode 0).")
    return order, endnodes


def _kf_model_dict(name, reach_ids, endnodes, datetime, timedelta, reach_values):
    """
    One tx_fast_hydrology model's dict (what Muskingum(...) takes, as in a model
    collection JSON file).

    name          model name (str)
    reach_ids     reach IDs in model order (position i = startnode i)
    endnodes      startnode of the reach each one drains into; the outlet points to
                  itself
    datetime, timedelta   start time (UTC) and time step of the model
    reach_values  None or DataFrame (index = reach IDs as str, no duplicates) with any
                  of the columns 'dx', 'K', 'X', 'o_t', taken in reach_ids order;
                  zeros for a column that is not given, an error for a reach without
                  a value in a given column
    """
    reach_ids = [str(r) for r in reach_ids]
    n = len(reach_ids)
    endnodes = np.asarray(endnodes, dtype=np.int64)
    if endnodes.size != n:
        raise ValueError(f'model {name}: expected {n} endnodes, got {endnodes.size}')
    if n and (endnodes.min() < 0 or endnodes.max() >= n):
        raise ValueError(f'model {name}: endnodes must be between 0 and {n - 1}')
    startnodes = np.arange(n, dtype=np.int64)          # 0 .. n-1
    if (startnodes == endnodes).sum() != 1:
        raise ValueError(f'model {name}: needs exactly one outlet (startnode == endnode)')

    def column(field):
        if reach_values is None or field not in reach_values.columns:
            return np.zeros(n, dtype=np.float64)
        values = reach_values[field].reindex(reach_ids)
        if values.isna().any():
            missing = values.index[values.isna()].tolist()
            raise ValueError(f"model {name}: '{field}' missing for {len(missing)} of {n} reaches, "
                             f"e.g. {missing[:5]}")
        return values.to_numpy(dtype=np.float64)

    return {
        'name': str(name),
        'datetime': datetime,
        'timedelta': timedelta,
        'reach_ids': reach_ids,
        'startnodes': startnodes,
        'endnodes': endnodes,
        'K': column('K'),
        'X': column('X'),
        'o_t': column('o_t'),
        'dx': column('dx'),
        'paths': [],
    }


def _prepare_reach_values(reach_values):
    """reach_values with str index (the type of reach_ids) and no duplicate IDs."""
    if reach_values is None:
        return None
    reach_values = reach_values.copy()
    reach_values.index = pd.Index(reach_values.index).astype(str)
    return reach_values[~reach_values.index.duplicated(keep="first")]


def _default_times(datetime, timedelta):
    """Placeholders when not given: 2022-08-22 00:00 UTC, 5 min."""
    datetime = pd.Timestamp('2022-08-22 00:00:00', tz='UTC') if datetime is None else pd.Timestamp(datetime)
    timedelta = pd.Timedelta(minutes=5) if timedelta is None else pd.Timedelta(timedelta)
    return datetime, timedelta


def _muskingum_collection(model_dicts, load_optional=True, **kwargs):
    """
    Muskingum models from model dicts, in a ModelCollection (`kwargs`, e.g. name=...).
    Muskingum computes alpha, beta, chi, gamma from K, X and timedelta when each model
    is created. Inflows i_t = sum of the upstream reaches' outflows o_t are then set
    here (outlet self-loop excluded) so they do not depend on the tx_fast_hydrology
    version: upstream Muskingum.init_states also adds the outlet's own outflow.
    """
    models = [Muskingum(model_dict, load_optional=load_optional) for model_dict in model_dicts]
   
    for model in models:
        i_t = np.zeros(model.n, dtype=np.float64)
        upstream_edges = model.startnodes != model.endnodes
        np.add.at(i_t, model.endnodes[upstream_edges], model.o_t_next[model.startnodes[upstream_edges]])
        model.init_states(o_t_next=model.o_t_next.copy(), i_t_next=i_t)
        model.o_t_prev[:] = model.o_t_next
        model.i_t_prev[:] = model.i_t_next
        model.save_state()

    return ModelCollection(models, **kwargs)


def model_collection_from_gage_subnetworks(gage_subnetworks, connections, datetime=None,
                                           timedelta=None, reach_values=None,
                                           load_optional=True, **kwargs):
    """
    Build the KF model collection directly from the gage subnetworks, without the
    packed 1-D array. Gives the same ModelCollection as
        model_collection_from_1dnp(build_gage_subnetworks_1dnp(gage_subnetworks, connections), ...)

    gage_subnetworks  dict returned by build_gage_subnetworks ({} when disabled)
    connections       t-route network.connections, {segment: [downstream segment]}
    datetime, timedelta, reach_values, load_optional, kwargs
                      as in model_collection_from_1dnp
    Subnetwork k becomes model k-1 ('0', '1', ...). Returns None when there are no
    gage subnetworks (gage_subnetworks.enabled is False or no gages).
    """
    gsn = gage_subnetworks or {}
    if not gsn.get("segments"):
        LOG.warning("model_collection_from_gage_subnetworks: no gage subnetworks "
                    "(data_assimilation_parameters.gage_subnetworks.enabled is False or no gages).")
        return None
    datetime, timedelta = _default_times(datetime, timedelta)
    reach_values = _prepare_reach_values(reach_values)

    model_dicts = []
    for k in sorted(gsn["segments"]):
        name = str(k - 1)
        order, endnodes = _order_subnetwork(gsn["segments"][k], connections, name)
        model_dicts.append(_kf_model_dict(name, order, endnodes, datetime, timedelta, reach_values))
    LOG.info(f"model_collection_from_gage_subnetworks: {len(model_dicts)} KF models.")
    return _muskingum_collection(model_dicts, load_optional=load_optional, **kwargs)


def build_gage_subnetworks_1dnp(gage_subnetworks, connections):
    """
    Pack the gage subnetworks (build_gage_subnetworks above) into one
    1-D int64 array for the KF models (model_collection_info_from_1dnp below):

        [name, n, reach_id x n, endnode x n,  name, n, reach_id x n, endnode x n, ...]

      name     : model name, 0, 1, 2, ... (subnetwork k -> model k-1)
      n        : number of flowpaths in the model
      reach_id : flowpath IDs; position i in this block is startnode i (0 .. n-1)
      endnode  : startnode of the flowpath that reach_id drains into, inside the
                 same model; 0 when it drains to nothing inside the model

    Flowpaths are ordered from the model outlet upstream (breadth-first), so the
    outlet is startnode 0 and its endnode 0 is a self-loop, which is how
    tx_fast_hydrology marks the outlet (startnodes == endnodes); see _order_subnetwork.
    Returns an empty array when gage subnetworks are not enabled.

    gage_subnetworks : dict returned by build_gage_subnetworks ({} when disabled)
    connections      : t-route network.connections, {segment: [downstream segment]}
    """
    gsn = gage_subnetworks or {}
    if not gsn.get("segments"):
        LOG.warning("gage_subnetworks_1dnp: no gage subnetworks (data_assimilation_parameters."
                    "gage_subnetworks.enabled is False or no gages); the array is empty.")
        return np.array([], dtype=np.int64)

    packed = []
    for k in sorted(gsn["segments"]):
        order, endnodes = _order_subnetwork(gsn["segments"][k], connections, str(k - 1))
        packed += [k - 1, len(order)] + order + endnodes

    LOG.info(f"gage_subnetworks_1dnp: {len(gsn['segments'])} KF models.")
    return np.asarray(packed, dtype=np.int64)


def model_collection_info_from_1dnp(gage_subnetworks_1dnp, datetime=None, timedelta=None,
                                    reach_values=None):
    """
    Build model_collection_info, the same structure as
        json.load(f, cls=ModelDecoder)
    from the packed 1-D array of build_gage_subnetworks_1dnp (above) instead of a
    JSON file.

    gage_subnetworks_1dnp = [name, n, reach_id x n, endnode x n,  name, n, ...]
        'name'        str                    '0', '1', ...
        'reach_ids'   list[str]              ['2430597', ...]   (position i = startnode i)
        'startnodes'  np.ndarray int64       0 .. n-1
        'endnodes'    np.ndarray int64       startnode of the downstream flowpath;
                                             the outlet points to itself (0)

    From `reach_values` (optional DataFrame, index = reach/segment IDs, any of the columns
    'dx', 'K', 'X', 'o_t'), taken in each model's reach_ids order; zeros for a column
    that is not given (see _kf_model_dict):
        'dx'          np.ndarray float64     reach length [m]
        'K'           np.ndarray float64     Muskingum K [s]
        'X'           np.ndarray float64     Muskingum X [-]
        'o_t'         np.ndarray float64     initial outflow [m3/s]

    Placeholders:
        'datetime'    pd.Timestamp UTC       2022-08-22 00:00:00+00:00 (or `datetime`)
        'timedelta'   pd.Timedelta           0 days 00:05:00           (or `timedelta`)
        'paths'       list                   []
    """
    a = np.asarray(gage_subnetworks_1dnp).ravel().astype(np.int64)
    datetime, timedelta = _default_times(datetime, timedelta)
    reach_values = _prepare_reach_values(reach_values)
    models = {}
    i = 0
    while i < a.size:
        # ---- unpack one model from the 1-D array --------------------------
        name = str(int(a[i]))                              # '0'
        n = int(a[i + 1])                                  # 44
        reach_ids = a[i + 2:i + 2 + n].tolist()
        endnodes = a[i + 2 + n:i + 2 + 2 * n].copy()
        if len(reach_ids) != n or endnodes.size != n:
            raise ValueError(f'model {name}: expected {n} reach ids and {n} endnodes')
        i += 2 + 2 * n

        model = _kf_model_dict(name, reach_ids, endnodes, datetime, timedelta, reach_values)
        models[name] = {'model': model, 'sinks': [], 'sources': []}
    return {'models': models, 'connections': {}}


def model_collection_from_1dnp(gage_subnetworks_1dnp, datetime=None, timedelta=None,
                               reach_values=None, load_optional=True, **kwargs):
    """
    Build the KF model collection from the packed array of build_gage_subnetworks_1dnp.
    (Formerly the classmethod ModelCollection.from_1dnp in muskingum.py.)

    reach_values  optional DataFrame (index = reach/segment IDs; columns dx, K, X, o_t),
                  see model_collection_info_from_1dnp.
    `kwargs` are passed to ModelCollection (e.g. name=...).
    """
    info = model_collection_info_from_1dnp(gage_subnetworks_1dnp, datetime, timedelta,
                                           reach_values=reach_values)
    return _muskingum_collection([model_info['model'] for model_info in info['models'].values()],
                                 load_optional=load_optional, **kwargs)


# ---------------------------------------------------------------------------
# Measurements: t-route usgs_df -> KF `measurements`
# Kept here so neither t-route nor tx_fast_hydrology needs KF-coupling code.
# ---------------------------------------------------------------------------
def _as_utc(timestamp):
    ts = pd.Timestamp(timestamp)
    return ts.tz_localize("UTC") if ts.tz is None else ts.tz_convert("UTC")

def _bmi_get(bmi, name):
    """A BMI variable's values (BMI 2.0 get_value into an array of the variable's
    grid size and type)."""
    dest = np.empty(bmi.get_grid_size(bmi.get_var_grid(name)), dtype=bmi.get_var_type(name))
    return bmi.get_value(name, dest)

def _inflows_from_outflows(model):
    """Inflow of each reach = sum of its upstream reaches' outflows (outlet self-loop
    excluded, as tx_fast_hydrology's _ax_bu does). The line sets each reach's inflow in the KF sub-model 
    to the sum of the outflows of the reaches directly upstream of it, within the same sub-model only. 
    It doesn't take outflow from other sub-models, or from any t-route segment outside the sub-model.
    A head reach of the sub-model gets inflow 0.  Lateral inflow isn't included. That stays in t-route.
    Does it affect the coupled results? No. In KalmanFilter.filter(), i_t_next isn't used to compute anything.
    filter() only adds a correction to i_t_next (i_t_next += i_t_gain) and stores it. The Interface sends only 
    the posterior outflow (o_t_next) back to t-route. t-route works out its own inflows when it routes the next step, 
    including from other sub-models and lateral inflow. """
    i_t = np.zeros(model.n, dtype=np.float64)
    upstream_edges = model.startnodes != model.endnodes
    np.add.at(i_t, model.endnodes[upstream_edges], model.o_t_next[model.startnodes[upstream_edges]])
    return i_t

def measurements_from_usgs_df(usgs_df, reach_ids, start_date, end_date, dt,
                              how="instantaneous", drop_gages_with_gaps=True):
    """
    Build the KF `measurements` table from t-route's DataAssimilation.usgs_df, with the
    same structure as `measurements` in run_model_collection_with_da.ipynb
    ("Gather gage measurements for event period"):

        index    DatetimeIndex, UTC, every `dt` seconds (freq set), name None
        columns  reach IDs as str (same type as model.reach_ids), name None
        values   float64 discharge [cms], no NaN

    usgs_df     t-route usgs_df: index = segment (flowpath) IDs, columns = naive UTC
                times every routing dt (e.g. 300 s), values in cms; t-route already
                QC'd them (<= 0 and failed QC -> NaN) and mapped gage -> segment, so
                no usgs_to_comid crosswalk is needed.
    reach_ids   all reach IDs of the KF model collection
    start_date, end_date   KF time window (t-route's start and end)
    dt          KF time step [s] (model_collection.timedelta)
    how         "instantaneous" (default): value at each KF time (linear between
                observation times). Identical to the notebook when obs are coarser
                than dt (e.g. hourly -> 5 min); when obs are finer (300 s obs, 900 s KF)
                it takes the 00:00, 00:15, ... values instead of averaging.
                "mean": the notebook's resample(dt).mean() exactly; when obs are
                finer than dt (300 s obs, 900 s KF) this averages e.g. 00:00-00:10
                into the 00:00 value.
    drop_gages_with_gaps   True = notebook rule (any NaN in the window drops the gage);
                False = keep gages with partial records and interpolate their gaps.
    """
    reach_ids = set(str(r) for r in reach_ids)

    m = usgs_df.T.astype(np.float64)                         # rows = time, columns = segments
    times = pd.DatetimeIndex(pd.to_datetime(m.index))
    m.index = times.tz_localize("UTC") if times.tz is None else times.tz_convert("UTC")
    m.index.name = None
    m.columns = pd.Index([str(c).replace("wb-", "") for c in m.columns], dtype=object)
    m = m.sort_index()

    # Same filters, same order, as the notebook cell
    m = m.loc[:, m.columns.isin(reach_ids)]                  # gages on modeled reaches
    m = m.loc[_as_utc(start_date):_as_utc(end_date)]         # event / KF window
    if drop_gages_with_gaps:
        m = m.dropna(axis=1)                                 # any gap -> drop gage
    else:
        m = m.dropna(axis=1, how="all")
    m = m.loc[:, ~(m == 0.).all(axis=0).values]              # all-zero gages
    m = m.loc[:, ~m.columns.duplicated()].copy()             # one gage per reach

    if len(m.index) == 0:
        raise ValueError(f"usgs_df has no observations between {start_date} and {end_date}.")

    # To the KF time step
    if how == "mean":
        m = m.resample(f"{dt}s").mean().interpolate().ffill().bfill()
    elif how == "instantaneous":
        # value AT each KF time (observation times must fall on the KF grid, as t-route's
        # routing-dt times do); between observations, linear interpolation as in the notebook
        m = m.resample(f"{dt}s").asfreq().interpolate().ffill().bfill()
    else:
        raise ValueError(f"how must be 'instantaneous' or 'mean', not {how!r}")
    if m.isna().any().any():
        raise ValueError("measurements still contain NaN: observation times do not fall on "
                         f"the KF time grid (every {dt} s); use how='mean'.")
    m.columns.name = None
    return m


def observation_availability(usgs_df, gage_reach_ids, start_date, end_date, dt,
                             how="instantaneous"):
    """
    Which gages have an observation at each KF time, from t-route's usgs_df before
    any gap filling (measurements_from_usgs_df fills gaps, so the KF table itself
    cannot tell an observation from a filled value).

    usgs_df         t-route usgs_df (index = segment IDs, columns = naive UTC times)
    gage_reach_ids  the KF's gage reaches (the measurements' columns), str
    start_date, end_date, dt, how   as in measurements_from_usgs_df
    Returns a bool DataFrame: index = KF times (UTC, every dt from start_date to
    end_date), columns = gage_reach_ids; True where
        how="instantaneous": usgs_df has a value at exactly that time
        how="mean":          usgs_df has at least one value in [t, t + dt), the
                             interval resample(dt).mean() averages into t
    A gage or time that usgs_df does not have is False.
    """
    gage_reach_ids = [str(g) for g in gage_reach_ids]
    times = pd.date_range(_as_utc(start_date), _as_utc(end_date), freq=f"{int(dt)}s")
    available = pd.DataFrame(False, index=times, columns=pd.Index(gage_reach_ids, dtype=object))
    if usgs_df is None or usgs_df.empty or not gage_reach_ids:
        return available

    # same table as measurements_from_usgs_df: rows = UTC times, columns = reach IDs (str)
    m = usgs_df.T.astype(np.float64)
    obs_times = pd.DatetimeIndex(pd.to_datetime(m.index))
    m.index = obs_times.tz_localize("UTC") if obs_times.tz is None else obs_times.tz_convert("UTC")
    m.columns = pd.Index([str(c).replace("wb-", "") for c in m.columns], dtype=object)
    m = m.sort_index()
    m = m.loc[:, ~m.columns.duplicated()]
    m = m.reindex(columns=gage_reach_ids)

    has_value = m.notna()
    if how == "mean":
        has_value = has_value.resample(f"{int(dt)}s").max().fillna(False).astype(bool)
    elif how != "instantaneous":
        raise ValueError(f"how must be 'instantaneous' or 'mean', not {how!r}")
    has_value = has_value.reindex(times).fillna(False).astype(bool)
    available.loc[:, :] = has_value.to_numpy()
    return available


def _check_cycle_times(t_star, restart_time, end_time, dt):
    """
    Stop with an error unless the cycle's times fall on t-route steps:
    - T* (= now - lookback) on the dt clock grid (e.g. 02:05, 02:10 for dt = 300 s; it
      need not be the top of the hour). usgs_df and the KF measurements are on that
      grid (resample(dt) bins from midnight), so a KF time off it would never have a
      measurement. Whole minutes too, since restart files are named to the minute.
    - the restart time T* + cycle a whole number of steps after T*, and within the run,
      so a step lands on it and the restart for the next cycle is written.
    """
    t_star_seconds = (t_star - t_star.normalize()).total_seconds()
    if t_star.second or t_star.microsecond or t_star_seconds % dt:
        raise ValueError(f"the cycle start T* = now - lookback = {t_star} is not on the t-route "
                         f"time grid (every {dt} s from midnight); choose now and lookback so it is.")
    steps_to_restart = (restart_time - t_star).total_seconds() / dt
    if abs(steps_to_restart - round(steps_to_restart)) > 1e-9:
        raise ValueError(f"the restart time T* + cycle = {restart_time} is not a whole number of "
                         f"t-route steps ({dt} s) after T* = {t_star}; no restart would be written.")
    if not t_star < restart_time <= end_time:
        raise ValueError(f"the restart time T* + cycle = {restart_time} must be after T* = {t_star} "
                         f"and no later than the end of the run, {end_time}.")


def _restart_folder(restart_parameters, output_parameters):
    """
    Folder of t-route's lite restart files, relative to its YAML's folder (or absolute):
    the folder of restart_parameters.lite_channel_restart_file, otherwise
    output_parameters.lite_restart.lite_restart_output_directory, otherwise restart/.
    """
    configured = (restart_parameters or {}).get("lite_channel_restart_file")
    if configured:
        return Path(configured).parent
    lite = ((output_parameters or {}).get("lite_restart") or {})
    return Path(lite.get("lite_restart_output_directory") or "restart")


def merge_observations(usgs_df, extra_measurements):
    """
    Add measurements from another source to t-route's usgs_df (e.g. estimates for a
    short window after the current time). Where both have a value, usgs_df's is kept.

    usgs_df             t-route usgs_df: index = segment IDs, columns = times (naive UTC)
    extra_measurements  None, or a DataFrame of the same layout (index = segment IDs,
                        columns = times, discharge in m3/s; NaN = none)
    Returns usgs_df with the extra segments and times added.
    """
    if extra_measurements is None or len(extra_measurements) == 0:
        return usgs_df

    def tidy(df):
        df = df.copy()
        times = pd.DatetimeIndex(pd.to_datetime(df.columns))
        df.columns = times.tz_convert("UTC").tz_localize(None) if times.tz is not None else times
        df.index = pd.Index(df.index).astype(np.int64)
        return df.astype(np.float64)

    extra = tidy(extra_measurements)
    if usgs_df is None or usgs_df.empty:
        return extra.sort_index(axis=1)
    return tidy(usgs_df).combine_first(extra).sort_index(axis=1)

# ONLY TEST
def inspect_model_summary(obj, max_items=3):
    print(f"\n--- Summary of Object: {type(obj).__name__} ---")
    for attr, val in vars(obj).items():
        # Handle NumPy Arrays
        if isinstance(val, np.ndarray):
            sample = val.ravel()[:max_items].tolist()
            print(f"{attr:<15} | Type: NumPy Array | Shape: {val.shape} | First {max_items}: {sample}...")
        
        # Handle Python Lists/Tuples/Sets
        elif isinstance(val, (list, tuple, set)):
            sample = list(val)[:max_items]
            print(f"{attr:<15} | Type: {type(val).__name__:<11} | Len: {len(val):<7} | First {max_items}: {sample}...")
            
        # Handle Standard Scalar Values (Strings, Floats, Ints, Dicts)
        else:
            print(f"{attr:<15} | Type: {type(val).__name__:<11} | Value: {val}")

# ONLY TEST
def dump_model_collection(model_collection, csv_path, label=""):
    """
    Write every attribute of every sub-model of `model_collection` to CSV.

      <csv_path>          one row per reach: sub-model name, position i, and every attribute
                          that has one value per reach (reach_ids, startnodes, endnodes,
                          indegree, K, X, dx, alpha, beta, chi, gamma, o_t_next, i_t_next, ...)
      <csv_path>_models   one row per sub-model: single-valued attributes (name, n, datetime,
                          timedelta, dt, sparse, callbacks, sinks/sources, saved-state time,
                          A/B shapes, number of paths)
    Attributes are found automatically, so anything added to the models later is included.
    `label` (e.g. "notebook", "bmi_KF") is added as a column, to compare two runs.
    """
    import pathlib
    import numpy as np
    import pandas as pd

    reach_tables, model_rows = [], []
    for name, model in model_collection.models.items():
        n = model.n
        per_reach = {}
        summary = {"label": label, "sub_model": name}
        attrs = dict(vars(model))
        for prop in ("datetime", "timedelta", "dt", "name"):         # properties not in vars()
            attrs[prop] = getattr(model, prop)
        for key, value in sorted(attrs.items()):
            key = key.lstrip("_")
            if key in ("logger",):
                continue
            one_per_reach = (
                (isinstance(value, np.ndarray) and value.ndim == 1 and len(value) == n) or
                (isinstance(value, (list, tuple)) and len(value) == n and
                 not any(isinstance(v, (list, tuple, dict, np.ndarray)) for v in value))
            )
            if one_per_reach:
                per_reach[key] = list(value)                           # one value per reach
            elif isinstance(value, np.ndarray):
                summary[key] = f"array shape {value.shape}"            # A, B (n x n)
            elif isinstance(value, dict):
                summary[key] = (list(value.keys()) if key == "callbacks"
                                else {k: (str(v) if not isinstance(v, np.ndarray) else f"array {v.shape}")
                                      for k, v in value.items()})      # saved_states
            elif isinstance(value, (list, tuple)):
                summary[key] = f"{type(value).__name__} of {len(value)}"   # paths, sinks, sources
            else:
                summary[key] = value                                   # n, datetime, timedelta, dt, sparse, ...
        table = pd.DataFrame(per_reach)
        table.insert(0, "i", np.arange(n))
        table.insert(0, "sub_model", name)
        table.insert(0, "label", label)
        reach_tables.append(table)
        model_rows.append(summary)

    csv_path = pathlib.Path(csv_path)
    reaches = pd.concat(reach_tables, ignore_index=True)
    first = ["label", "sub_model", "i", "reach_ids", "startnodes", "endnodes", "indegree"]
    reaches = reaches[[c for c in first if c in reaches] + [c for c in reaches if c not in first]]
    reaches.to_csv(csv_path, index=False)
    models_path = csv_path.with_name(csv_path.stem + "_models" + csv_path.suffix)
    pd.DataFrame(model_rows).to_csv(models_path, index=False)
    print(f"model_collection written: {csv_path} ({len(reaches)} reaches x {reaches.shape[1]} columns), "
          f"{models_path} ({len(model_rows)} sub-models)")
    return reaches


class Interface:
    def __init__(self, yaml_file_path_troute, *, extra_measurements=None,
                 model_collection_from="gage_subnetworks", measurement_resample="instantaneous",
                 drop_gages_with_gaps=False):
        """
        t-route, alone or coupled to the Kalman filter (KF), both through their BMIs.
        The t-route YAML is the only configuration file:
          - start_datetime, restart files, dt and nts set the simulation window, for
            t-route and the KF;
          - data_assimilation_parameters.streamflow_da chooses the streamflow DA:
              streamflow_kalman_filter: True   t-route + KF (gage_subnetworks.enabled
                                               must be True: the KF's sub-models)
              streamflow_nudging: True         t-route alone, with its own nudging
              both False                       t-route alone, no streamflow DA
            (t-route does not allow both True)

        yaml_file_path_troute  t-route YAML
        extra_measurements     KF only: measurements from another source, added to
                               t-route's usgs_df (see merge_observations), e.g.
                               estimates for a short window after now
        model_collection_from  KF only: how the KF sub-models are built from the gage
                               subnetworks: "gage_subnetworks" (directly, default) or
                               "1dnp" (via the packed 1-D array); same result
        measurement_resample   KF only: "instantaneous" (default) or "mean", see
                               measurements_from_usgs_df
        drop_gages_with_gaps   KF only: False (default) keeps a gage with gaps (e.g. a
                               record that ends early) and fills them for the table only:
                               the KF uses a gage only at times with a real measurement.
                               True drops a gage with any gap in the window.
        For an operational hourly cycle with a lookback, use Interface.run_cycle.
        """
        self.yaml_file_path_troute = Path(yaml_file_path_troute)
        self._extra_measurements = extra_measurements
        self.model_collection_from = str(model_collection_from).strip().lower()
        if self.model_collection_from not in ("gage_subnetworks", "1dnp"):
            raise ValueError(f"model_collection_from must be 'gage_subnetworks' or '1dnp', "
                             f"not {model_collection_from!r}")
        self.measurement_resample = measurement_resample
        self.drop_gages_with_gaps = bool(drop_gages_with_gaps)

        #OLD: self.troute_bmi = BmiTroute()
        self.troute_bmi = bmi_troute()      # src/bmi_troute.py (troute_model.py underneath)
        self.kf_bmi = None                  # bmi_kf, created when the t-route YAML turns the KF on

        #self.index_crosswalk_cache = None

        self._time_history = []
        self._discharge_history = []
        self._reach_columns = None
        self._kf_log = []          # one row per step with the KF on: which sub-models it filtered

        self._initialize_models()
        #self._verify_compatibility()
        

    def _initialize_models(self):
        original_dir = os.getcwd()
        try:
            os.chdir(self.yaml_file_path_troute.parent)
            # The t-route YAML has no bmi_parameters, so the BMI reads the network,
            # initial states (restart files), lateral inflow and DA observations for
            # the whole simulation from the files in it, with t-route's own readers.
            self.troute_bmi.initialize(self.yaml_file_path_troute.name)           
        finally:
            os.chdir(original_dir)

        # t-route objects behind the BMI, read here only to set up the KF (network
        # topology, gages, usgs_df, parameters); update() uses BMI calls only
        self.troute_core = self.troute_bmi._model
        network = self.troute_core._network   
        self._troute_start = _as_utc(network.t0)          # BMI time 0     
        # Simulation window, fixed here for the whole simulation (t-route has read its
        # lateral inflow and observations for it): from the t-route YAML only,
        #   start  restart_parameters.start_datetime
        #   end    start + forcing_parameters.nts * forcing_parameters.dt
        # The KF uses the same window. To simulate another window, create a new
        # Interface with another YAML (run_cycle does this with a copy of the YAML).
        end_seconds = self.troute_bmi.get_end_time()
        if not end_seconds < 1e12:                        # no nts in the t-route YAML
            raise ValueError("the t-route YAML needs forcing_parameters.nts: it sets the end "
                             "of the simulation, for t-route and the KF.")
        self._troute_end = self._troute_start + pd.Timedelta(seconds=end_seconds)

        # KF time step = t-route routing dt (forcing_parameters.dt in the t-route YAML, e.g. 300 s).
        # It sets the model collection's timedelta, hence the Muskingum coefficients, the KF
        # step and the time step of the measurements built below. Each update() routes
        # t-route this long, then filters once.
        self.kf_dt = int(self.troute_core._forcing_parameters["dt"])

        # positions of t-route's channel segments on its BMI segment grid
        segment_ids = _bmi_get(self.troute_bmi, "channel_segment__id")
        self._segment_position = pd.Series(np.arange(segment_ids.size), index=segment_ids)

        # Streamflow DA chosen in the t-route YAML: the KF (coupled here) or t-route's own
        # nudging (inside t-route), or none
        streamflow_da = (self.troute_core._data_assimilation_parameters or {}).get("streamflow_da") or {}
        self.kalman_filter = bool(streamflow_da.get("streamflow_kalman_filter", False))
        self.nudging = bool(streamflow_da.get("streamflow_nudging", False))
        if not self.kalman_filter:
            # t-route alone (with nudging if it is on): no KF, nothing to filter
            self._obs_available = pd.DataFrame(dtype=bool)
            self._kf_segment_ids, self._kf_outlets, self._kf_gages = {}, {}, {}
            LOG.info("streamflow_kalman_filter is off in the t-route YAML: t-route runs alone"
                     + (" with nudging." if self.nudging else ", without streamflow DA."))
            return
        self.kf_bmi = bmi_kf()

        # Gage subnetworks from t-route's network (built here, not inside t-route)
        self.gage_subnetworks = build_gage_subnetworks(
            network,
            self.troute_core._data_assimilation_parameters,
            getattr(self.troute_core._data_assimilation, "usgs_df", None),  # only for observed_gages_only

        )

        # Build the KF model collection and hand it to the KF before it initializes.
        # datetime is a placeholder; bmi_kf.prepare_model sets the start time (t-route's).
        # model_collection_from (Interface argument) chooses how (same result either way):
        #   gage_subnetworks (default)  directly from the subnetwork dict
        #                               - Use this when t-route and the KF run in one Python process through the Interface, as now. 
        #   1dnp                        via the packed 1-D array (self.gage_subnetworks_1dnp)
        #                               - Use this Only if you plan to pass the topology through a BMI to a KF that can't read 
        #                                 t-route's objects directly, or need the array format for comparison with older results.
        # 
        if not self.gage_subnetworks.get("segments"):
            raise ValueError("streamflow_kalman_filter is True, but there are no gage subnetworks for the "
                             "KF: set data_assimilation_parameters.gage_subnetworks.enabled: True in the "
                             "t-route YAML (and check that the network has gages).")
        # Reach values from t-route's BMI outputs at time 0, by segment ID (taken in
        # each sub-model's reach_ids order). After initialize() they hold t-route's
        # initial states, i.e. what it read from its channel restart file, so the KF
        # starts from exactly the state t-route starts from:
        #   dx   <- channel__length                                  [m]
        #   o_t  <- channel_exit_water_x-section__volume_flow_rate    [m3/s]  (qd0)
        #   K    <- channel_water_flow__muskingum_k                  [s]     (k0)
        #   X    <- channel_water_flow__muskingum_x                  [-]     (x0)
        # A segment without a value (e.g. not in the restart file) is NaN there, and
        # building the model collection stops with the KF reaches that lack it.
        reach_values = pd.DataFrame({
            "dx": _bmi_get(self.troute_bmi, "channel__length"),
            "o_t": _bmi_get(self.troute_bmi, "channel_exit_water_x-section__volume_flow_rate"),
            "K": _bmi_get(self.troute_bmi, "channel_water_flow__muskingum_k"),
            "X": _bmi_get(self.troute_bmi, "channel_water_flow__muskingum_x"),
        }, index=_bmi_get(self.troute_bmi, "channel_segment__id"))
   
        if self.model_collection_from == "1dnp":
            self.gage_subnetworks_1dnp = build_gage_subnetworks_1dnp(
                self.gage_subnetworks, network.connections)
            self.kf_bmi.troute_model_collection = model_collection_from_1dnp(
                self.gage_subnetworks_1dnp,
                datetime=_as_utc(network.t0),
                timedelta=pd.Timedelta(seconds=self.kf_dt),
                reach_values=reach_values,
            )
        else:
            self.kf_bmi.troute_model_collection = model_collection_from_gage_subnetworks(
                self.gage_subnetworks,
                network.connections,
                datetime=_as_utc(network.t0),
                timedelta=pd.Timedelta(seconds=self.kf_dt),
                reach_values=reach_values,
            )
        
        # Build the KF measurements from t-route's usgs_df and hand them to the KF. The
        # model collection's reach IDs are t-route segment IDs, the same IDs as usgs_df.
        model_collection = self.kf_bmi.troute_model_collection
        # test only
        #dump_model_collection(model_collection, "model_collection_Interface.csv", label="Interface")

        usgs_df = getattr(self.troute_core._data_assimilation, "usgs_df", None)
        # Extra measurements (self._extra_measurements) for the KF only (not t-route's nudging), e.g. 
        # estimates for a short window after the current time T, so the KF keeps filtering past T in the
        # operational cycle (source not decided yet). Same layout as usgs_df: index =
        # segment IDs, columns = UTC times, values = m3/s (NaN = none). Merged into usgs_df
        # in _initialize_models (merge_observations): real observations win where both
        # exist. None (default) = real observations only.
        usgs_df = merge_observations(usgs_df, self._extra_measurements)
        if usgs_df is not None and not usgs_df.empty:
            self.kf_bmi.troute_measurements = measurements_from_usgs_df(
                usgs_df,
                reach_ids=[r for model in model_collection.models.values() for r in model.reach_ids],
                start_date=self._troute_start,
                end_date=self._troute_end,
                dt=self.kf_dt,
                how=self.measurement_resample,
                drop_gages_with_gaps=self.drop_gages_with_gaps,
            )
            # which gage has a real observation (not a filled gap) at each KF time;
            # run()/update() filter a sub-model at a time with the gages that have one
            self._obs_available = observation_availability(
                usgs_df,
                self.kf_bmi.troute_measurements.columns,
                start_date=self._troute_start,
                end_date=self._troute_end,
                dt=self.kf_dt,
                how=self.measurement_resample,
            )
        else:
            LOG.warning("streamflow_kalman_filter is True, but t-route has no USGS observations "
                        "(usgs_df is empty): the KF will not filter.")
            self._obs_available = pd.DataFrame(dtype=bool)

        # the KF's start and end: t-route's
        self.kf_bmi.troute_start_date = self._troute_start
        self.kf_bmi.troute_end_date = self._troute_end
        self.kf_bmi.initialize()

        # For update(): each sub-model's reach IDs as t-route segment IDs (int), in the
        # sub-model's own order, and its outlet (transmissive boundary)
        self._kf_segment_ids = {
            name: np.asarray(model.reach_ids, dtype=np.int64)
            for name, model in self.kf_bmi.model_collection.models.items()
        }
        self._kf_outlets = {
            name: model.startnodes[model.startnodes == model.endnodes].item()
            for name, model in self.kf_bmi.model_collection.models.items()
        }
        # each sub-model's gage reaches (str); none when no KF is bound to it (no gage
        # with measurements)
        self._kf_gages = {
            name: [str(g) for g in model.callbacks["kf"].gage_reach_ids] if "kf" in model.callbacks else []
            for name, model in self.kf_bmi.model_collection.models.items()
        }

        all_ids = np.concatenate(list(self._kf_segment_ids.values())) if self._kf_segment_ids else np.zeros(0, dtype=np.int64)
        missing = pd.Index(all_ids).difference(self._segment_position.index)
        if len(missing) > 0:
            raise ValueError(f"{len(missing)} KF reach(es) are not on t-route's segment grid, "
                             f"e.g. {list(missing[:5])}")       

    def _troute_time(self, bmi=None):
        """t-route's current model time (UTC): BMI time [s] after the start."""
        bmi = bmi or self.troute_bmi
        return self._troute_start + pd.Timedelta(seconds=bmi.get_current_time())
    

    def _troute_states(self, bmi=None):
        """
        t-route's channel states at its current time, by segment ID, from its BMI
        outputs: qd0 (discharge, m3/s), x0 (Muskingum X) and k0 (Muskingum K, s) of
        the last routing step.
        """
        bmi = bmi or self.troute_bmi
        return pd.DataFrame({
            "qd0": _bmi_get(bmi, "channel_exit_water_x-section__volume_flow_rate"),
            "x0": _bmi_get(bmi, "channel_water_flow__muskingum_x"),
            "k0": _bmi_get(bmi, "channel_water_flow__muskingum_k"),
        }, index=_bmi_get(bmi, "channel_segment__id"))
    

    def _troute_discharge(self, bmi=None):
        """
        Discharge that t-route starts its next update from, by segment ID: its
        current discharge, with the initial discharge set for the next update
        (e.g. the KF posterior) in its place.
        """
        bmi = bmi or self.troute_bmi
        discharge = self._troute_states(bmi)["qd0"].copy()
        initial = _bmi_get(bmi, "channel_exit_water_x-section__initial_volume_flow_rate")
        given = np.isfinite(initial)
        discharge.iloc[given] = initial[given]
        return discharge
     

    # -----------------------------------------------------------------------
    # Running
    #   run()        the whole simulation window of the t-route YAML: start_datetime
    #                -> start_datetime + nts * dt (all nts steps), with the KF wherever
    #                there are measurements. The window is fixed once the Interface is
    #                created; there is no way to stop inside it.
    #   update()     one step (BMI style): KF at t, then t-route t -> t + dt
    #   run_cycle()  the operational cycle (lookback, cycle and forecast hours), in its
    #                own window: see "Operational cycle"
    # All of them go through the same three pieces: _filter_now (KF at t), _record,
    # _route (t-route t -> t + dt).
    #
    # Order of a coupled step (t = t-route's current time):
    #   1. KF at t:  t-route's state at t (q_t, with k_t, x_t of the step that ended at
    #                t; at t0 the restart's q0, k0, x0) is the prior; the KF filters
    #                it with the measurements at t -> q_t*.
    #   2. t-route:  routes t -> t + dt starting from q_t* -> q_t+dt, k_t+dt, x_t+dt.
    # Then time is t + dt and the step repeats. So the first filter is at t0, on the
    # restart state, before any routing.
    # -----------------------------------------------------------------------
    def run(self, use_kf=True, record=True):
        """
        Simulate the t-route YAML's window: from t-route's current time (start_datetime
        when nothing has run yet) to start_datetime + nts * dt, i.e. all nts steps; the
        number of steps comes from nts, not from the caller.

        use_kf   True (default): at every time from the start to the end of the window,
                 the KF filters t-route's state for each sub-model with at least one gage
                 measured then, using only those gages (_kf_models_with_observations),
                 and t-route routes from the posterior. A sub-model with no gage
                 measured at that time is not filtered: its error covariance is only
                 carried forward
                 (P = A P A' + Q). Nothing to do when the KF is off in the t-route YAML.
                 False: t-route alone (with its nudging if on).
        record   record t-route's discharge at every time of the window
                 (get_results_dataframe): the posterior where the KF filtered at that
                 time, otherwise t-route's own discharge.

        The KF filters at most once per time (e.g. a time already filtered by update()).
        """
        for _ in range(self._steps_left()):
            # The loop runs once per routing step, nts times. Each pass works at the step's start time, 
            # then routes:
            if use_kf:
                self._filter_now()                  # 1. KF at t -> q_t*
            if record:
                self._record()                      # discharge at t (q_t* where filtered)
            self._route()                           # 2. t-route t -> t + dt
                                           
        # The last self._route() above takes t-route to end simulation time of T-Route, but
        # nothing has filtered or recorded at the end simuation time. Thus, one more loop here.
        # the end of the window: KF there too (no routing after it), then record
        if use_kf:
            self._filter_now()
        if record:
            self._record()

    def _steps_left(self):
        """Steps from t-route's current time to the end of its window (start + nts * dt)."""
        return int(round((self._troute_end - self._troute_time()).total_seconds() / self.kf_dt))

    def update(self):
        """One coupled step without recording: KF at t (if not done yet), then t-route t -> t + dt."""
        self._filter_now()
        self._route()

    def _route(self):
        """t-route routes one step, t -> t + kf_dt, from its initial discharge (the KF
        posterior where it was set)."""
        self.troute_bmi.update_until(self.troute_bmi.get_current_time() + self.kf_dt)

    def _filter_now(self):
        """
        KF at t-route's current time t, once per time:
          a. t-route's state at t (discharge = prior, K and X) goes to every KF
             sub-model, aligned by segment ID to the sub-model's reach_ids; the KF
             clock is set to t.
          b. Sub-models with at least one gage measured at t are filtered with those
             gages only (e.g. gages a, b, c until a stops, then b and c, then c); the
             others only carry their covariance forward.
          c. The posterior of the filtered sub-models is t-route's initial discharge
             for its next step.
        Nothing when the KF is off (t-route alone).
        """
        if self.kf_bmi is None:
            return
        t_now = self._troute_time()
        # KF BMI clock = t-route's time, at every KF time (also when nothing is filtered)
        # Hence, 
        # t-route	kf_bmi.get_current_time()	kf_bmi.get_current_datetime()
        # 02:00	                0	                    02:00
        # 02:05	                300	                    02:05
        # ...                   ...                      ...
        self.kf_bmi.set_current_time((t_now - self._troute_start).total_seconds())

        # once per time (kept on the KF model)
        if getattr(self.kf_bmi, "_coupled_filter_time", None) == t_now:
            return
        self.kf_bmi._coupled_filter_time = t_now
        models = self.kf_bmi.model_collection.models

        # a. t-route -> KF, by segment ID (all sub-models: the covariance of an
        #    unfiltered one is carried forward with these K and X too)
        states = self._troute_states()
        for name, model in models.items():
            ids = self._kf_segment_ids[name]
            state = states.reindex(ids)
            if state[["qd0", "x0", "k0"]].isna().any().any():
                missing = ids[state[["qd0", "x0", "k0"]].isna().any(axis=1).to_numpy()]
                raise ValueError(f"t-route has no state for KF sub-model {name} reach(es) "
                                 f"{missing[:5].tolist()} at {t_now}")

            # Muskingum K, X of t-route's step that ended at t (at t0: from the restart)
            model.K[:] = state["k0"].to_numpy(np.float64)
            model.X[:] = state["x0"].to_numpy(np.float64)
            model.compute_muskingum_coeffs()
            model.set_transmissive_boundary(self._kf_outlets[name])   # recomputing resets the outlet

            # prior discharge at t, and the inflows that go with it
            model.o_t_next[:] = state["qd0"].to_numpy(np.float64)
            # housekeeping only: i_t_next isn't used to compute the posterior discharge or P in coupled mode:
            model.i_t_next[:] = _inflows_from_outflows(model)

            # KF clock = t-route's time, so the filter takes the measurement at t
            model.datetime = t_now

        # b. filter the sub-models with measurements at t; carry the others' covariance
        # gaged: lists the sub-models that have gages at all, regardless of time and available measurement
        gaged = [name for name, gages in self._kf_gages.items() if gages]
        # gages_now: It lists only sub-models with at least one gage measured at t. A sub-model whose gages all
        # lack a measurement at t isn't in it at all.
        gages_now = self._kf_models_with_observations(t_now)    # {sub-model: gages measured at t}
        filtered = list(gages_now)
        # skipped lists the sub-models that have gages but no measurement at the current time t.
        skipped = [name for name in gaged if name not in gages_now]
        self._kf_log.append({"time": t_now, "filtered": filtered, "no_observations": skipped,
                             "gages_used": gages_now})

        # each filtered sub-model's KF uses only its gages measured at t
        for name, gages in gages_now.items():
            kf = models[name].callbacks["kf"]
            kf.available = np.asarray(kf.measurements.columns.isin(gages))

        for name in skipped:
            self._predict_covariance(models[name])
        if not filtered:
            return                               # nothing to filter: t-route's discharge stands

        # unbind the skipped sub-models' filters for this update only
        # It temporarily takes the Kalman filter off the skipped sub-models, so the KF step that follows 
        # filters only the sub-models that have measurements at t.
        # Why it's needed: Each sub-model keeps its callbacks in a dictionary, model.callbacks. 
        # Its Kalman filter is stored under the key "kf". self.kf_bmi.update() runs the KF's coupled step over 
        # every sub-model, and each sub-model then calls its "kf" callback, i.e. KalmanFilter.filter(). 
        # There's no option to run only some of them. Without this line, a skipped sub-model would filter too,
        # using whatever its measurement table holds at t: a filled-in value or the last one, not a real measurement.

        # For every sub-model in skipped (it has gages but no measurement at t), this removes its "kf" filter from model.
        # callbacks and keeps it in the dictionary unbound. After this line, those sub-models have no filter attached, so 
        # the next steps starting from self.kf_bmi.update() can't filter them precisely at callback.__on_simulation_start__()
        # in def simulate_iter of class Muskingum
        unbound = {name: models[name].callbacks.pop("kf") for name in skipped}
        try:
            # This runs the KF step: update() → update_until() → _run_async(simulate()) → one _simulate per sub-model. 
            # Only sub-models that still have "kf" attached, the filtered ones, run their filter. The skipped ones pass 
            # through unchanged. They already had their P predicted, in _predict_covariance, just before.
            self.kf_bmi.update()
        finally:
            # This puts each detached filter back on its sub-model, the same object with the same P, so the sub-model 
            # can be filtered again at a later time when its gages report. finally makes this happen in every case:
            # - after update() finishes normally, as here, once your breakpoint is passed;
            # - or if update(), or anything else in the try, raises an error. The filters are put back first, then 
            #   the error continues to the caller.
            for name, kf in unbound.items():
                models[name].callbacks["kf"] = kf

        # c. KF -> t-route: posterior of the filtered sub-models, at their reaches'
        #    positions on t-route's segment grid, for its next step
        
        # reach_list: all the reach IDs in the KF's sub-models. posterior[i] is the discharge of reach reach_list[i]
        reach_list = np.asarray(self.kf_bmi.get_value_ptr("reach_list")).astype(np.int64)
        # posterior has a value for every reach of every sub-model. For the sub-models that weren't filtered, 
        # the value is t-route's own discharge at t, the prior.
        posterior = np.asarray(self.kf_bmi.get_value_ptr("posterior_discharge"), dtype=np.float64)
        # filtered_ids: the reach IDs of all filtered sub-models into one array
        filtered_ids = np.concatenate([self._kf_segment_ids[name] for name in filtered])
        # Keep: True where the reach belongs to a filtered sub-model.
        keep = np.isin(reach_list, filtered_ids)
        # 1. Before the next line, t-route's input channel_exit_water_x-section__initial_volume_flow_rate is NaN on 
        # every segment. It's reset to NaN after each use.
        # 2. set_value_at_indices writes the posterior only at the positions in 
        # self._segment_position.loc[reach_list[keep]], the reaches of filtered sub-models. All other positions stay NaN.
        # 3. At t-route's next update_until (routing t → t + dt), t-route's BMI reads the input segment by segment:
        # - a value → start this segment from it (the posterior);
        # - NaN → start from t-route's own discharge at t (unchanged).
        # It then resets the input to NaN, so it's used for this one step only.        
        self.troute_bmi.set_value_at_indices(
            "channel_exit_water_x-section__initial_volume_flow_rate",
            self._segment_position.loc[reach_list[keep]].to_numpy(),
            posterior[keep],
        )

    def _kf_models_with_observations(self, time):
        """
        KF sub-models to filter at `time` and the gages to filter them with:
        {sub-model: [its gages with an observation at that time]}, for each sub-model
        with at least one (observation_availability). A time outside the KF window,
        or not on its time grid, has none.
        """
        available = self._obs_available
        if available.empty or time not in available.index:
            return {}
        row = available.loc[time]
        gages_now = {}
        for name, gages in self._kf_gages.items():
            measured = [g for g in gages if bool(row.get(g, False))]
            if measured:
                gages_now[name] = measured
        return gages_now

    @staticmethod
    def _predict_covariance(model):
        """
        Carry a sub-model's KF error covariance forward one step without a
        measurement: P = A P A' + Q, the prediction half of KalmanFilter.filter, with
        the sub-model's current Muskingum coefficients (this step's K and X).
        """
        kf = model.callbacks.get("kf")
        if kf is None:
            return
        sub_startnodes = model.startnodes[model.indegree == 0]
        out = np.empty(kf.P_t_next.shape)
        P_t_next = _aqat_par(kf.P_t_next, out, sub_startnodes, model.endnodes,
                             model.alpha, model.beta, model.chi, model.indegree)
        P_t_next += kf.Q_cov
        kf.P_t_prev = kf.P_t_next
        kf.P_t_next = P_t_next
        kf.datetime = model.datetime

    def _record(self):
        """Record t-route's current time and discharge (with the KF posterior where it
        filtered at this time). If this time is already the last one recorded (e.g.
        the end of the previous run, now filtered), that row is replaced."""
        time = self._troute_time()
        discharge = self._troute_discharge()
        if self._reach_columns is None:
            self._reach_columns = discharge.index
        row = discharge.reindex(self._reach_columns).to_numpy(np.float64).copy()
        if self._time_history and self._time_history[-1] == time:
            self._discharge_history[-1] = row
        else:
            # self._time_histor: a list of times, one per recorded step. Each entry is t-route's 
            # current time when _record() ran.
            self._time_history.append(time)
            # It's a list of rows, one per entry in _time_history. Each row covers t-route's 
            # whole channel segment grid, not just the KF domain:
            # Segments	                                                                Value at t
            # reaches of KF sub-models filtered at t	                                posterior
            # reaches of KF sub-models not filtered at t (skipped or without gages)	    t-route's own discharge at t
            # segments outside every KF sub-model	                                    t-route's own discharge at t
            self._discharge_history.append(row)

    # -----------------------------------------------------------------------
    # Operational cycle (one process per cycle, see run_cycle.py)
    #
    # A special application of t-route + KF. Unlike run(), it does not use the YAML's
    # start_datetime and nts: it sets its own window from lookback_hours,
    # forecast_hours and cycle_hours, in a copy of the t-route YAML (start_datetime =
    # T*, restart file at T*, nts = (lookback + forecast) / dt; a warning if the
    # YAML's nts differs), and creates its Interface from that copy.
    #
    # A cycle at clock time T (`now`):
    #   T* = T - lookback       t-route starts here, from the restart written at T* by
    #                           an earlier cycle (posterior q where there were
    #                           measurements, otherwise t-route's own; k, x of the
    #                           step into T*)
    #   KF period               every step from T* up to the last time with a
    #                           measurement (up to T, or later when there are
    #                           estimates after T): KF at t, then t-route t -> t + dt
    #   forecast                t-route alone to T + forecast
    #   restart for next cycle  written at T* + cycle (= next cycle's T*), after the KF
    #                           at that time if there was one
    # With lookback 0 the cycle starts at T from the restart at T.
    # -----------------------------------------------------------------------
    @classmethod
    def run_cycle(cls, yaml_file_path_troute, now, lookback_hours=1.0,
                  forecast_hours=6.0, cycle_hours=1.0, output_dir=None,
                  extra_measurements=None, keep_cycle_configs=False, **interface_options):
        """
        Run one operational cycle at clock time `now` (see the outline above) and write
        its results. The t-route YAML is the usual one (it also turns the KF or t-route's
        nudging on, see Interface); the cycle writes a copy of it next to the original
        with its own times (start_datetime, restart files, nts) and removes it
        afterwards. With the KF off, the cycle is t-route alone (with nudging if on).

        now                 cycle clock time T (naive = UTC)
        lookback_hours      T* = now - lookback_hours: where t-route starts (restart)
        forecast_hours      the run ends at now + forecast_hours
        cycle_hours         time to the next cycle: the restart for it is written at
                            T* + cycle_hours
        output_dir          where results go (default: <t-route YAML folder>/output/kf_cycles)
        extra_measurements  measurements from another source, e.g. estimates after now
                            (see merge_observations)
        keep_cycle_configs  keep the cycle's t-route YAML copy (for checking)
        interface_options   KF settings passed to Interface (model_collection_from,
                            measurement_resample, drop_gages_with_gaps)
        Returns the Interface after the run; its files are listed in .cycle_outputs.
        """
        troute_yaml = Path(yaml_file_path_troute).resolve()
        now = _as_utc(now)
        t_star = now - pd.Timedelta(hours=float(lookback_hours))
        restart_time = t_star + pd.Timedelta(hours=float(cycle_hours))
        end_time = now + pd.Timedelta(hours=float(forecast_hours))
        stamp = f"{now:%Y%m%d%H%M}"

        # ---- the cycle's copy of the t-route YAML (next to the original, so its
        #      relative paths still hold)
        with open(troute_yaml) as f:
            troute_cfg = yaml.safe_load(f)
        compute = troute_cfg.setdefault("compute_parameters", {})
        restart_params = compute.setdefault("restart_parameters", {})
        forcing_params = compute.setdefault("forcing_parameters", {})
        dt = int(forcing_params["dt"])
        n_steps = (end_time - t_star).total_seconds() / dt
        if n_steps < 1 or abs(n_steps - round(n_steps)) > 1e-9:
            raise ValueError(f"the cycle {t_star} -> {end_time} is not a whole number of "
                             f"t-route steps of {dt} s.")
        n_steps = int(round(n_steps))
        _check_cycle_times(t_star, restart_time, end_time, dt)
        restart_folder = _restart_folder(restart_params, troute_cfg.get("output_parameters"))
        restart_params["start_datetime"] = f"{t_star:%Y-%m-%d %H:%M:%S}"
        restart_params["lite_channel_restart_file"] = str(restart_folder / f"channel_restart_{t_star:%Y%m%d%H%M}")
        if restart_params.get("lite_waterbody_restart_file"):
            restart_params["lite_waterbody_restart_file"] = str(
                restart_folder / f"waterbody_restart_{t_star:%Y%m%d%H%M}")
        yaml_nts = forcing_params.get("nts")
        if yaml_nts is not None and int(yaml_nts) != n_steps:
            LOG.warning(f"nts in {troute_yaml.name} is {yaml_nts}; this cycle uses nts = {n_steps} "
                        f"({lookback_hours} h lookback + {forecast_hours} h forecast, dt = {dt} s), "
                        f"{t_star} -> {end_time}.")
        forcing_params["nts"] = n_steps

        # the KF (if on) runs over the same window: the cycle's start_datetime and nts
        cycle_troute_yaml = troute_yaml.with_name(f".cycle_{stamp}_{troute_yaml.name}")
        with open(cycle_troute_yaml, "w") as f:
            yaml.safe_dump(troute_cfg, f, sort_keys=False)

        try:
            interface = cls(cycle_troute_yaml, extra_measurements=extra_measurements,
                            **interface_options)
        finally:
            if not keep_cycle_configs:
                cycle_troute_yaml.unlink(missing_ok=True)

        restart_dir = troute_yaml.parent / restart_folder
        output_dir = Path(output_dir) if output_dir else troute_yaml.parent / "output" / "kf_cycles"
        interface._run_cycle_steps(n_steps, restart_time, restart_dir)
        interface.cycle_outputs = interface._write_cycle_outputs(output_dir, stamp)
        return interface

    def _run_cycle_steps(self, n_steps, restart_time, restart_dir):
        """
        The cycle's steps from t-route's start time T*: at every time t up to the last
        measurement, KF at t (sub-models with measurements at t) then t-route t -> t + dt;
        after that t-route alone. The restart for the next cycle is written at
        restart_time, after the KF at that time. A sub-model without measurements at t
        gets only the covariance prediction at t; this goes on up to restart_time even
        when all measurements stop before it, so the saved P is the one at restart_time.
        Every time is recorded, with a phase column: "kf" up to the last measurement,
        then "forecast"; "troute" at every time when the KF is off (t-route alone, with
        or without its nudging).
        """
        self._load_kf_restart(restart_dir)                # KF error covariance from the last cycle
        last_kf_time = self.last_measurement_time()
        self._phase = []
        for k in range(n_steps + 1):
            t = self._troute_time()
            in_kf_period = last_kf_time is not None and t <= last_kf_time
            if in_kf_period or t <= restart_time:
                # KF at t -> posterior at t, for the sub-models with measurements at t;
                # the others get only the covariance prediction (P = A P A^T + Q).
                # Also after the last measurement, up to the restart time, so the P
                # saved for the next cycle is carried to the restart time (no
                # measurements there: t-route's discharge is left as it is).
                self._filter_now()
            if t == restart_time:
                self.write_restart(restart_dir)           # next cycle's start
            self._record()
            if self.kf_bmi is None:
                self._phase.append("troute")
            else:
                self._phase.append("kf" if in_kf_period else "forecast")
            if k < n_steps:
                self._route()                             # t-route t -> t + dt

    def last_measurement_time(self):
        """The last KF time with a measurement at any gage, or None."""
        available = getattr(self, "_obs_available", None)
        if available is None or available.empty:
            return None
        any_gage = available.any(axis=1)
        return any_gage[any_gage].index.max() if any_gage.any() else None

    def write_restart(self, restart_dir):
        """
        Write t-route's lite restart files at its current time t, as t-route writes them
        (channel_restart_<t>, waterbody_restart_<t>), with the KF posterior as qd0 where
        the KF filtered at t; k0, x0 are those of t-route's step into t. Also writes the
        KF error covariance (kf_restart_<t>.npz) for the next cycle.
        """
        t = self._troute_time()
        network = self.troute_core._network
        q0 = network.q0.copy()
        discharge = self._troute_discharge()             # with the posterior where filtered
        common = q0.index.intersection(discharge.index)
        q0.loc[common, "qd0"] = discharge.loc[common].to_numpy()
        nhd_io.write_lite_restart(q0, network._waterbody_df, t.tz_convert(None).to_pydatetime(),
                                  {"lite_restart_output_directory": str(restart_dir)})

        covariances = {}
        models = self.kf_bmi.model_collection.models if self.kf_bmi is not None else {}
        for name, model in models.items():
            kf = model.callbacks.get("kf")
            if kf is not None:
                covariances[f"{name}__P"] = np.asarray(kf.P_t_next)
                covariances[f"{name}__reach_ids"] = np.asarray(model.reach_ids, dtype=str)
        if covariances:
            np.savez(Path(restart_dir) / f"kf_restart_{t:%Y%m%d%H%M}.npz", **covariances)
        LOG.info(f"cycle restart written at {t} in {restart_dir}")

    def _load_kf_restart(self, restart_dir):
        """
        KF error covariance at the start time from the last cycle (kf_restart_<t>.npz),
        for each sub-model with the same reaches; otherwise the KF's initial one.
        """
        if self.kf_bmi is None:
            return
        path = Path(restart_dir) / f"kf_restart_{self._troute_time():%Y%m%d%H%M}.npz"
        if not path.is_file():
            LOG.info(f"no KF restart {path}; the KF starts from its initial covariance")
            return
        saved = np.load(path)
        for name, model in self.kf_bmi.model_collection.models.items():
            kf = model.callbacks.get("kf")
            key = f"{name}__P"
            if kf is None or key not in saved:
                continue
            if list(saved[f"{name}__reach_ids"]) != [str(r) for r in model.reach_ids]:
                LOG.warning(f"KF restart {path}: sub-model {name} has other reaches; not used")
                continue
            kf.P_t_next = saved[key].copy()
            kf.P_t_prev = saved[key].copy()

    def _write_cycle_outputs(self, output_dir, stamp):
        """The cycle's discharge (all times, with the phase) and KF log as CSV files."""
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        results = self.get_results_dataframe()
        results.insert(0, "phase", self._phase[:len(results)])
        discharge_file = output_dir / f"cycle_{stamp}_discharge.csv"
        kf_log_file = output_dir / f"cycle_{stamp}_kf_log.csv"
        results.to_csv(discharge_file, index_label="time")
        self.get_kf_log().to_csv(kf_log_file, index=False)
        return {"discharge": discharge_file, "kf_log": kf_log_file}

    def get_kf_log(self):
        """Per KF time: time, sub-models filtered, sub-models without measurements."""
        return pd.DataFrame(self._kf_log)

    def get_results_dataframe(self):
        """Constructs and returns the DataFrame on-demand after the forecast simulation."""
        if not self._time_history:
            return pd.DataFrame()

        return pd.DataFrame(
            self._discharge_history,
            index=self._time_history,
            columns=self._reach_columns
        )