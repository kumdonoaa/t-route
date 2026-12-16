import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd
import copy
import logging
import pathlib
import time
from collections import defaultdict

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

from tx_fast_hydrology.bmi_KF import BmiKF
from tx_fast_hydrology.muskingum import Muskingum, ModelCollection

LOG = logging.getLogger("")


# ---------------------------------------------------------------------------
# Gage subnetworks: t-route network -> KF model collection
#   build_gage_subnetworks       t-route network          -> subnetwork dict
#   build_gage_subnetworks_1dnp  subnetwork dict          -> packed 1-D int64 array
#   model_collection_from_1dnp   packed 1-D array         -> tx_fast_hydrology ModelCollection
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
    and usgs_df; build_gage_subnetworks_1dnp packs the result for the KF model collection.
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
    tx_fast_hydrology marks the outlet (startnodes == endnodes).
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
        segs = set(gsn["segments"][k])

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
            LOG.warning(f"gage_subnetworks_1dnp: model {k - 1} has {len(outlets)} outlets "
                        f"{outlets}; outlets other than {order[0]} point to it (endnode 0).")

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
    that is not given:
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
    datetime = pd.Timestamp('2022-08-22 00:00:00', tz='UTC') if datetime is None else pd.Timestamp(datetime)
    timedelta = pd.Timedelta(minutes=5) if timedelta is None else pd.Timedelta(timedelta)
    if reach_values is not None:
        reach_values = reach_values.copy()
        reach_values.index = pd.Index(reach_values.index).astype(str)     # same type as reach_ids
        reach_values = reach_values[~reach_values.index.duplicated(keep="first")]
    models = {}
    i = 0
    while i < a.size:
        # ---- from the 1-D array ------------------------------------------
        name = str(int(a[i]))                              # '0'
        n = int(a[i + 1])                                  # 44
        reach_ids = [str(r) for r in a[i + 2:i + 2 + n].tolist()]

        endnodes = a[i + 2 + n:i + 2 + 2 * n].copy()
        if len(reach_ids) != n or endnodes.size != n:
            raise ValueError(f'model {name}: expected {n} reach ids and {n} endnodes')
        if endnodes.min() < 0 or endnodes.max() >= n:
            raise ValueError(f'model {name}: endnodes must be between 0 and {n - 1}')

        startnodes = np.arange(n, dtype=np.int64)          # 0 .. n-1
        if (startnodes == endnodes).sum() != 1:
            raise ValueError(f'model {name}: needs exactly one outlet (startnode == endnode)')
        i += 2 + 2 * n

        # ---- reach values (t-route), in reach_ids order -------------------
        def column(field):
            if reach_values is None or field not in reach_values.columns:
                return np.zeros(n, dtype=np.float64)
            values = reach_values[field].reindex(reach_ids)
            if values.isna().any():
                missing = values.index[values.isna()].tolist()
                raise ValueError(f"model {name}: '{field}' missing for {len(missing)} of {n} reaches, "
                                 f"e.g. {missing[:5]}")
            return values.to_numpy(dtype=np.float64)

        model = {
            'name': name,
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
        models[name] = {'model': model, 'sinks': [], 'sources': []}
    return {'models': models, 'connections': {}}


def model_collection_from_1dnp(gage_subnetworks_1dnp, datetime=None, timedelta=None,
                               reach_values=None, load_optional=True, **kwargs):
    """
    Build the KF model collection from the packed array of build_gage_subnetworks_1dnp.
    (Formerly the classmethod ModelCollection.from_1dnp in muskingum.py.)

    reach_values  optional DataFrame (index = reach/segment IDs; columns dx, K, X, o_t),
                  see model_collection_info_from_1dnp. Muskingum computes alpha, beta,
                  chi, gamma from K, X and `timedelta` when each model is created.
    `kwargs` are passed to ModelCollection (e.g. name=...).
    """
    info = model_collection_info_from_1dnp(gage_subnetworks_1dnp, datetime, timedelta,
                                           reach_values=reach_values)
    models = [Muskingum(model_info['model'], load_optional=load_optional)
              for model_info in info['models'].values()]
    # Inflows i_t = sum of the upstream reaches' outflows o_t. Set here (outlet self-loop
    # excluded) so it does not depend on the tx_fast_hydrology version: upstream
    # Muskingum.init_states also adds the outlet's own outflow to its inflow.
    for model in models:
        i_t = np.zeros(model.n, dtype=np.float64)
        upstream_edges = model.startnodes != model.endnodes
        np.add.at(i_t, model.endnodes[upstream_edges], model.o_t_next[model.startnodes[upstream_edges]])
        model.init_states(o_t_next=model.o_t_next.copy(), i_t_next=i_t)
        model.o_t_prev[:] = model.o_t_next
        model.i_t_prev[:] = model.i_t_next
        model.save_state()
    return ModelCollection(models, **kwargs)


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
    excluded, as tx_fast_hydrology's _ax_bu does)."""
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
    start_date, end_date   KF time window (KF.yaml)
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


class Interface:
    def __init__(self, yaml_file_path_troute, yaml_file_path_KF):
        self.yaml_file_path_troute = Path(yaml_file_path_troute)
        self.yaml_file_path_KF = Path(yaml_file_path_KF)

        #OLD: self.troute_model = BmiTroute()
        self.troute_model = bmi_troute()      # src/bmi_troute.py (troute_model.py underneath)
        self.KF_model = BmiKF()

        #self.index_crosswalk_cache = None

        self._time_history = []
        self._discharge_history = []
        self._reach_columns = None
        
        self._initialize_models()
        #self._verify_compatibility()
        

    def _initialize_models(self):
        original_dir = os.getcwd()
        try:
            os.chdir(self.yaml_file_path_troute.parent)
            # The t-route YAML has no bmi_parameters, so the BMI reads the network,
            # initial states (restart files), lateral inflow and DA observations for
            # the whole simulation from the files in it, with t-route's own readers.
            self.troute_model.initialize(self.yaml_file_path_troute.name)           
        finally:
            os.chdir(original_dir)

        # t-route objects behind the BMI, read here only to set up the KF (network
        # topology, gages, usgs_df, parameters); update() uses BMI calls only
        self.troute = self.troute_model._model
        network = self.troute._network   
        self._troute_start = _as_utc(network.t0)          # BMI time 0     

        # Gage subnetworks from t-route's network (built here, not inside t-route)
        self.gage_subnetworks = build_gage_subnetworks(
            network,
            self.troute._data_assimilation_parameters,
            getattr(self.troute._data_assimilation, "usgs_df", None),  # only for observed_gages_only

        )
        self.gage_subnetworks_1dnp = build_gage_subnetworks_1dnp(
            self.gage_subnetworks, network.connections)

        # KF time step = t-route routing dt (forcing_parameters.dt in the t-route YAML, e.g. 300 s).
        # It sets the model collection's timedelta, hence the Muskingum coefficients, the KF
        # step and the time step of the measurements built below. Each update() routes
        # t-route this long, then filters once.
        self.kf_dt = int(self.troute._forcing_parameters["dt"])

        # KF settings used below (KF.yaml): start/end dates, measurement settings, ...
        kf_config = self.KF_model.load_config(self.yaml_file_path_KF)

        # Build the KF model collection and hand it to the KF model before it initializes
        # (BmiKF.load_and_build_inputs uses it instead of network_file_path).
        # datetime is a placeholder; BmiKF.prepare_model sets the start time from KF.yaml.
        if len(self.gage_subnetworks_1dnp) > 0:
            # Reach values from t-route's BMI outputs at time 0, by segment ID (taken in
            # each sub-model's reach_ids order). After initialize() they hold t-route's
            # initial states, i.e. what it read from its channel restart file, so the KF
            # starts from exactly the state t-route starts from:
            #   dx   <- channel__length                                  [m]
            #   o_t  <- channel_exit_water_x-section__volume_flow_rate    [m3/s]  (qd0)
            #   K    <- channel_water_flow__muskingum_k                  [s]     (k0)
            #   X    <- channel_water_flow__muskingum_x                  [-]     (x0)
            # A segment without a value (e.g. not in the restart file) is NaN there, and
            # model_collection_from_1dnp stops with the KF reaches that lack it.
            reach_values = pd.DataFrame({
                "dx": _bmi_get(self.troute_model, "channel__length"),
                "o_t": _bmi_get(self.troute_model, "channel_exit_water_x-section__volume_flow_rate"),
                "K": _bmi_get(self.troute_model, "channel_water_flow__muskingum_k"),
                "X": _bmi_get(self.troute_model, "channel_water_flow__muskingum_x"),
            }, index=_bmi_get(self.troute_model, "channel_segment__id"))
            if self._troute_start != _as_utc(kf_config["start_date"]):
                LOG.warning(f"t-route starts at {self._troute_start}, but the KF start_date is "
                            f"{_as_utc(kf_config['start_date'])}")

            self.KF_model.troute_model_collection = model_collection_from_1dnp(
                self.gage_subnetworks_1dnp,
                datetime=_as_utc(network.t0),
                timedelta=pd.Timedelta(seconds=self.kf_dt),
                reach_values=reach_values,
            )

        # Build the KF measurements from t-route's usgs_df and hand them to the KF model
        # (BmiKF.load_and_build_inputs uses them instead of measurement_file_path +
        # usgs_to_comid_file_path). Only with the t-route model collection: its reach IDs
        # are t-route segment IDs, the same IDs as usgs_df.
        model_collection = getattr(self.KF_model, "troute_model_collection", None)
        usgs_df = getattr(self.troute._data_assimilation, "usgs_df", None)
        if model_collection is not None and usgs_df is not None and not usgs_df.empty:
            kf_config = self.KF_model.load_config(self.yaml_file_path_KF)
            truthy = ["true", "1", "yes", "t"]
            self.KF_model.troute_measurements = measurements_from_usgs_df(
                usgs_df,
                reach_ids=[r for model in model_collection.models.values() for r in model.reach_ids],
                start_date=kf_config["start_date"],
                end_date=kf_config["end_date"],
                dt=self.kf_dt,
                how=kf_config.get("measurement_resample", "instantaneous"),
                drop_gages_with_gaps=kf_config.get("drop_gages_with_gaps", "true").strip().lower() in truthy,
            )

        try:
            os.chdir(self.yaml_file_path_KF.parent)
            self.KF_model.initialize(self.yaml_file_path_KF.name)
        finally:
            os.chdir(original_dir)

        # For update(): each sub-model's reach IDs as t-route segment IDs (int), in the
        # sub-model's own order, and its outlet (transmissive boundary)
        self._kf_segment_ids = {
            name: np.asarray(model.reach_ids, dtype=np.int64)
            for name, model in self.KF_model.model_collection.models.items()
        }
        self._kf_outlets = {
            name: model.startnodes[model.startnodes == model.endnodes].item()
            for name, model in self.KF_model.model_collection.models.items()
        }
        # positions of t-route's channel segments on its BMI segment grid
        segment_ids = _bmi_get(self.troute_model, "channel_segment__id")
        self._segment_position = pd.Series(np.arange(segment_ids.size), index=segment_ids)
        all_ids = np.concatenate(list(self._kf_segment_ids.values())) if self._kf_segment_ids else np.zeros(0, dtype=np.int64)
        missing = pd.Index(all_ids).difference(self._segment_position.index)
        if len(missing) > 0:
            raise ValueError(f"{len(missing)} KF reach(es) are not on t-route's segment grid, "
                             f"e.g. {list(missing[:5])}")       

    #def _verify_compatibility(self):
        #dt_troute = self.troute_model.get_time_step()
        #dt_kf = self.KF_model.get_time_step()
        #if dt_troute != dt_kf:
        #    raise ValueError(f"Time step mismatch: Troute ({dt_troute}) vs KF ({dt_kf})")

        #start_troute = self.troute_model.get_start_datetime()
        #start_kf = self.KF_model.get_start_datetime()

        #start_KF should be ahead of t-route by dt_troute.
        #if start_troute != start_kf - pd.Timedelta(seconds=dt_troute):
        #    raise ValueError(f"Start datetime mismatch: Troute ({start_troute}) should be ahead of KF ({start_kf}) by {dt_troute} seconds")

    def _troute_time(self, bmi=None):
        """t-route's current model time (UTC): BMI time [s] after the start."""
        bmi = bmi or self.troute_model
        return self._troute_start + pd.Timedelta(seconds=bmi.get_current_time())
    

    def _troute_states(self, bmi=None):
        """
        t-route's channel states at its current time, by segment ID, from its BMI
        outputs: qd0 (discharge, m3/s), x0 (Muskingum X) and k0 (Muskingum K, s) of
        the last routing step.
        """
        bmi = bmi or self.troute_model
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
        bmi = bmi or self.troute_model
        discharge = self._troute_states(bmi)["qd0"].copy()
        initial = _bmi_get(bmi, "channel_exit_water_x-section__initial_volume_flow_rate")
        given = np.isfinite(initial)
        discharge.iloc[given] = initial[given]
        return discharge
     

    def update(self):
        '''
        import pdb; pdb.set_trace()
        # 1. Update troute model first
        self.troute_model.update()

        # 2. Build the crosswalk cache if this is the very first update
        if self.index_crosswalk_cache is None:
            self._reach_columns = self.troute_model.get_value_ptr("reach_list")
            self._build_cache()


        # 3. Pass values from Troute -> KF
        self.KF_model.set_value("k", self.troute_model.get_value_ptr("k"))
        self.KF_model.set_value("x", self.troute_model.get_value_ptr("x"))
        self.KF_model.set_value("initial_discharge", self.troute_model.get_value_ptr("discharge"))

        # 4. KF parses sorted arrays into unsorted clusters using the cache
        self.KF_model.update_k_x_discharge(self.index_crosswalk_cache)

        # 5. Update KF model
        self.KF_model.update()

        discharge = self.KF_model.get_value_ptr("discharge")

        # 7. Pass the computed discharge from KF -> Troute for the next time step
        self.troute_model.set_value("initial_discharge", discharge)
        '''
        """
        One coupled step of kf_dt seconds:
          1. t-route routes from its current time t to t + kf_dt.
          2. Its discharge (prior), K and X at t + kf_dt go to each KF sub-model,
             aligned by segment ID to the sub-model's reach_ids; the KF clock is
             set to t + kf_dt.
          3. The KF filters at t + kf_dt (coupled mode: no routing in the KF).
          4. The posterior is t-route's initial discharge for the next update.
        """
        # 1. t-route: one step
        self.troute_model.update_until(self.troute_model.get_current_time() + self.kf_dt)
        t_now = self._troute_time()

        # 2. t-route -> KF, by segment ID
        states = self._troute_states()
        for name, model in self.KF_model.model_collection.models.items():
            ids = self._kf_segment_ids[name]
            state = states.reindex(ids)
            if state[["qd0", "x0", "k0"]].isna().any().any():
                missing = ids[state[["qd0", "x0", "k0"]].isna().any(axis=1).to_numpy()]
                raise ValueError(f"t-route has no state for KF sub-model {name} reach(es) "
                                 f"{missing[:5].tolist()} at {t_now}")

            # Muskingum K, X of t-route's step t -> t + kf_dt, and the coefficients
            model.K[:] = state["k0"].to_numpy(np.float64)
            model.X[:] = state["x0"].to_numpy(np.float64)
            model.compute_muskingum_coeffs()
            model.set_transmissive_boundary(self._kf_outlets[name])   # recomputing resets the outlet

            # prior discharge at t + kf_dt, and the inflows that go with it
            model.o_t_next[:] = state["qd0"].to_numpy(np.float64)
            model.i_t_next[:] = _inflows_from_outflows(model)

            # KF clock = t-route's time, so the filter takes the measurement at t + kf_dt
            model.datetime = t_now

        # 3. KF: filter at t + kf_dt
        self.KF_model.update()

        # 4. KF -> t-route: posterior discharge for the next update, at the KF reaches'
        # positions on t-route's segment grid
        reach_list = np.asarray(self.KF_model.get_value_ptr("reach_list")).astype(np.int64)
        posterior = np.asarray(self.KF_model.get_value_ptr("posterior_discharge"), dtype=np.float64)
        self.troute_model.set_value_at_indices(
            "channel_exit_water_x-section__initial_volume_flow_rate",
            self._segment_position.loc[reach_list].to_numpy(),
            posterior,      
        )

        
    def warmup_with_KF(self, num_steps=96):
        """Prepare the t-route model for simulation by exchanging information between t-route and KF for a specified number of warmup steps."""
        for _ in range(num_steps):
            self.update()


    def warmup_without_KF(self, num_steps=96):
        """Prepare the t-route model for simulation by updating it without involving the KF model for a specified number of warmup steps."""
        for _ in range(num_steps):
            self.troute_model.update_until(self.troute_model.get_current_time() + self.kf_dt)


    def forecast_only(self, num_steps=96):
        '''
        troute_model_forecast = copy.deepcopy(self.troute_model)

        #output the first time step as well
        self._time_history.append(troute_model_forecast.get_current_datetime())
        discharge = troute_model_forecast.get_value_ptr("discharge")
        self._discharge_history.append(discharge.copy())

        """Update the t-route model for a specified number of steps without involving the KF model."""
        for _ in range(num_steps):
            troute_model_forecast.update()
            # 6. Save the forecast outputs to the history lists for later retrieval
            current_time = troute_model_forecast.get_current_datetime()

            self._time_history.append(current_time)

            discharge = troute_model_forecast.get_value_ptr("discharge")
            self._discharge_history.append(discharge.copy())

        # discharge = troute_model_forecast.get_value_ptr("discharge")
        del troute_model_forecast  # Clean up the forecast model to free memory
        '''
        """Update a copy of the t-route model for a specified number of steps (kf_dt each) without involving the KF model."""
        troute_model_forecast = copy.deepcopy(self.troute_model)
        # output the first time step as well: the discharge the forecast starts from
        # (including the last KF posterior, which the copy applies on its first update)
        discharge = self._troute_discharge(troute_model_forecast)
        self._reach_columns = discharge.index
        self._time_history.append(self._troute_time(troute_model_forecast))
        self._discharge_history.append(discharge.to_numpy().copy())
 
        for _ in range(num_steps):
            troute_model_forecast.update_until(troute_model_forecast.get_current_time() + self.kf_dt)
            # Save the forecast outputs to the history lists for later retrieval
            self._time_history.append(self._troute_time(troute_model_forecast))
            discharge = self._troute_states(troute_model_forecast)["qd0"].reindex(self._reach_columns)
            self._discharge_history.append(discharge.to_numpy(np.float64).copy())
        del troute_model_forecast  # Clean up the forecast model to free memory      

    def get_results_dataframe(self):
        """Constructs and returns the DataFrame on-demand after the forecast simulation."""
        if not self._time_history:
            return pd.DataFrame()

        return pd.DataFrame(
            self._discharge_history,
            index=self._time_history,
            columns=self._reach_columns
        ) 