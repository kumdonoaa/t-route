"""
BMI wrapper for KF code base.

This class exposes Muskingum and KF model through BMI.

Written and tested by: Sonam Lama (slama@ua.edu)

"""


import asyncio
import threading
import itertools

import numpy as np
import pandas as pd

from tx_fast_hydrology.simulation import AsyncSimulation
from tx_fast_hydrology.da import KalmanFilter


def describe(mc, label):
    print(f'===== {label} =====')
    print('sub-models :', list(mc.models.keys()))
    print('datetime   :', mc.datetime, '| timedelta:', mc.timedelta)
    for name, m in mc.models.items():
        print(f'--- sub-model {name}: {type(m).__name__}, n={m.n}')
        print('  reach_ids  first/last 3:', m.reach_ids[:3], m.reach_ids[-3:])
        print('  outlet idx :', np.flatnonzero(m.startnodes == m.endnodes),
            '| headwaters:', int((m.indegree == 0).sum()))
        for f in ['startnodes', 'endnodes', 'indegree', 'K', 'X', 'dx',
                'alpha', 'beta', 'chi', 'gamma', 'o_t_next', 'i_t_next']:
            a = np.asarray(getattr(m, f), dtype=float)
            print(f'  {f:<10} shape={a.shape} sum={a.sum():.6f} '
                f'min={a.min():.4f} max={a.max():.4f} first3={np.round(a[:3], 4)}')
        print('  datetime   :', m.datetime, '| timedelta:', m.timedelta)
        print('  callbacks  :', list(m.callbacks), '| sinks/sources:', len(m.sinks), len(m.sources))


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


class KalmanFilterAvailableGages(KalmanFilter):
    """
    tx_fast_hydrology's KalmanFilter, filtering at each time with only the gages that
    have a measurement then. The coupling (Interface._filter_now) sets `available`
    before each filter: one bool per gage, in the order of self.measurements.columns
    (None or all True = every gage, exactly KalmanFilter.filter).

    With some gages missing, filter() runs on the subset: the gage selector s, the
    measurement noise R_cov and the measurement vector Z are reduced to the available
    gages for that call (s and R_cov are put back after it). Everything else (the
    covariance prediction, gain, posterior and its spread over the sub-model) is
    KalmanFilter.filter unchanged.
    """

    def __init__(self, model, measurements, Q_cov, R_cov, P_t_init):
        super().__init__(model, measurements, Q_cov, R_cov, P_t_init)
        self.available = None        # bool per gage (measurements.columns order), set per time
        self._use = None             # the mask in use during filter()

    def filter(self):
        mask = None if self.available is None else np.asarray(self.available, dtype=bool)
        if mask is None or mask.all():
            # If there's no mask, or every gage is available, it runs the original KalmanFilter.filter() as is 
            # and returns. Nothing below runs. This is the usual case when all gages report.
            return super().filter()                      # every gage: unchanged
        if not mask.any():
            raise ValueError("KalmanFilterAvailableGages: no gage available; the coupling "
                             "should not filter this sub-model at this time.")
        full_s, full_R = self.s, self.R_cov
        s = full_s.copy()
        s[self.reach_indices[~mask]] = False             # reaches of the missing gages
        self.s = s
        self.R_cov = full_R[np.ix_(mask, mask)]
        self._use = mask
        try:
            # This runs the original KalmanFilter.filter() with the reduced s, R_cov and Z: 
            # the prediction of P, the gain, the posterior discharge and the posterior P. 
            # Those use the whole sub-model and are unchanged. The return hands back whatever 
            # filter() returns.
            return super().filter()
        finally:
            # It always runs once the try block is left, whichever way that happens.
            # This puts back the full s and R_cov and clears _use, so the next time step starts 
            # from the full set of gages and gets its own mask.
            self.s, self.R_cov, self._use = full_s, full_R, None

    def interpolate_input(self, datetime, method="linear"):
        """Measurements at `datetime`; only the available gages while filtering a subset."""
        z = super().interpolate_input(datetime, method)
        return z if self._use is None else np.asarray(z)[self._use]


class bmi_kf:
    """
    BMI wrapper for the TX fast hydrology Kalman filter, coupled to t-route only:
    t-route routes; at each KF time this filters t-route's discharge with the gage
    observations (Interface/Interface.py drives both).
    """

    _INPUT_VAR_NAMES = ("k", "x", "prior_discharge")
    _OUTPUT_VAR_NAMES = ("reach_list", "posterior_discharge")

    # ------------------------------------------------------------------
    # Coupling inputs, set by the Interface (Interface/Interface.py) before initialize():
    #   troute_model_collection  ModelCollection built from t-route's gage subnetworks
    #                            (reach IDs = t-route segment IDs, K/X/o_t from t-route)
    #   troute_measurements      gage observations from t-route's usgs_df: index = KF
    #                            times (UTC), columns = reach IDs (str); may be empty
    #   troute_start_date,       t-route's simulation window (start_datetime and
    #   troute_end_date          start + nts * dt in the t-route YAML)
    # This BMI runs only coupled to t-route: t-route routes, the KF filters. There is
    # no configuration file, no forcing and no stand-alone routing.
    # ------------------------------------------------------------------
    troute_model_collection = None
    troute_measurements = None
    troute_start_date = None
    troute_end_date = None
    dump_model_collection_csv = None # optional CSV path: write the model collection (debugging)

    def _coupling_inputs(self):
        """The coupling inputs set by the Interface; stops when one is missing."""
        missing = [name for name in ("troute_model_collection", "troute_start_date", "troute_end_date")
                   if getattr(self, name) is None]
        if missing:
            raise RuntimeError(f"bmi_kf runs only coupled to t-route: set {', '.join(missing)} "
                               "(the Interface does) before initialize().")
        model_collection = self.troute_model_collection
        dt = int(model_collection.timedelta.total_seconds())
        start = pd.Timestamp(self.troute_start_date)
        end = pd.Timestamp(self.troute_end_date)
        times = pd.date_range(start, end, freq=f"{dt}s")
        reach_ids = list(itertools.chain.from_iterable(
            model.reach_ids for model in model_collection.models.values()))

        measurements = self.troute_measurements
        if measurements is None:                          # no observations at all
            measurements = pd.DataFrame(index=times, dtype=np.float64)

        # inputs: t-route routes, so the KF gets no lateral inflow; zeros on the KF time
        # grid, one column per KF reach (AsyncSimulation slices them by reach_ids)
        inputs = pd.DataFrame(0.0, index=times, columns=reach_ids)
        return model_collection, measurements, inputs, dt, start

    def prepare_model(self, model_collection, measurements, dt, start):
        """Bind a Kalman filter to every sub-model with gages, set the outlets as
        transmissive boundaries, and set the KF clock to t-route's start."""
        for model in model_collection.models.values():
            model_sites = [
                reach_id for reach_id in model.reach_ids if reach_id in measurements.columns
            ]
            if model_sites:
                basin_measurements = measurements[model_sites]
                Q_cov = 1.0 * np.eye(model.n)
                R_cov = 1.0 * np.eye(basin_measurements.shape[1])
                P_t_init = Q_cov.copy()
                kf = KalmanFilterAvailableGages(model, basin_measurements, Q_cov, R_cov, P_t_init)
                model.bind_callback(kf, key="kf")

        for model in model_collection.models.values():
            outlet = model.startnodes[model.startnodes == model.endnodes].item()
            model.set_transmissive_boundary(outlet)

        for model in model_collection.models.values():
            model.datetime = start                        # t-route's start: the first KF time
        return model_collection

    def initialize(self, config_file=None):
        """
        Set up the KF from the coupling inputs (see above). `config_file` is not used:
        it is only there for the BMI signature.
        """
        (
            self.model_collection,
            self.measurements,
            self.inputs,
            self.dt,
            start,
        ) = self._coupling_inputs()

        # only test
        if self.dump_model_collection_csv:
            dump_model_collection(self.model_collection, self.dump_model_collection_csv, label="bmi_kf")
        
        self.model_collection = self.prepare_model(
            self.model_collection,
            self.measurements,
            self.dt,
            start,
        )
        # coupled: each simulate() only filters at the current time (t-route routes)
        self.simulation = AsyncSimulation(self.model_collection, self.inputs, coupled_to_troute=True)
        self.outputs_da = None
        self.input_var_store = {name: None for name in self._INPUT_VAR_NAMES}
        self.output_var_store = {name: None for name in self._OUTPUT_VAR_NAMES}

        self._start_datetime = self.model_collection.datetime
        self._start_time = 0.0
        self._current_time = self._start_time
        self._time_step = float(self.model_collection.timedelta.total_seconds())
        self._end_time = (pd.Timestamp(self.troute_end_date) - start).total_seconds()
        self._initialized = True
        self._sorted_indices = None

    def update(self):
        self.update_until(time_window=self.model_collection.timedelta.total_seconds())

    def update_until(self, time_window):
        # check this call is made after initialize()
        self._require_initialized()
        model_timestep = self.model_collection.timedelta.total_seconds()
        if time_window % model_timestep != 0:
            raise ValueError(
                "time_window must be expressible as a multiple of "
                f"model_collection.timedelta. {model_timestep}"
            )
        # troute-kf coupler always have n_steps = 1.
        # self.model_collection.timedelta is set by dt in troute yaml file.
        n_steps = int(time_window / model_timestep)
        for _ in range(n_steps):
            # self.simulation.simulate() creates the coroutine. Python looks up simulate on 
            # the AsyncSimulation object and calls it. Because it's async def, Python:
            # - creates a frame for this call, with self set to the AsyncSimulation instance and no other locals yet;
            # - sets that frame's position to the start of the body of async def simulate(self)
            # - wraps the frame in a coroutine object and returns it, without executing the first line after async def simulate(self)
            # After that, self._run_async(coro) is called with that object
            outputs_da = self._run_async(
                self.simulation.simulate()
            )
            self.outputs_da = pd.concat(
                [series for series in outputs_da.values()],
                axis=1,
            )
            self.output_var_store["reach_list"] = self.outputs_da.columns

            # the posterior at the time just filtered; the model collection's clock has
            # already moved one step ahead.
            # Again, Because of "model.datetime += model.timedelta" in async def _simulate(), the clock is at t + dt, 
            # so subtracting one step finds the row at t, the posterior just computed.
            self.output_var_store["posterior_discharge"] = self.outputs_da.loc[
                self.model_collection.datetime - self.model_collection.timedelta
            ].values

        #sort the reach_list once and apply everytime when updating
        if self._sorted_indices is None:
            self._sorted_indices = np.argsort(self.output_var_store["reach_list"])
            
        self.output_var_store["reach_list"] = self.output_var_store["reach_list"][self._sorted_indices]
        self.output_var_store["posterior_discharge"] = self.output_var_store["posterior_discharge"][self._sorted_indices]


    def finalize(self):
        self._require_initialized()
        self._initialized = False

    def get_component_name(self):
        return "TX Fast Hydrology BMI"

    def get_input_item_count(self):
        return len(self.input_var_store)

    def get_output_item_count(self):
        return len(self.output_var_store)

    def get_start_time(self):
        return self._start_time

    def get_end_time(self):
        return self._end_time

    def get_start_datetime(self):
        return self._start_datetime

    def set_current_time(self, time):
        """
        Coupling: set the BMI clock to t-route's current time, in seconds since the start
        (the time of the KF step being taken). Called by the Interface at every KF time,
        so get_current_time() always matches t-route.
        """
        self._require_initialized()
        self._current_time = float(time)

    def get_current_datetime(self):
        """The date and time of get_current_time() (start date + BMI time)."""
        return self._start_datetime + pd.Timedelta(seconds=self._current_time)
    
    def get_current_time(self):
        return self._current_time

    def get_time_step(self):
        return self._time_step

    def get_time_units(self):
        return "s"

    def get_input_var_names(self):
        return tuple(self.input_var_store.keys())

    def get_output_var_names(self):
        return tuple(self.output_var_store.keys())

    def get_var_type(self, name):
        self._validate_name(name)
        return type(self.input_var_store[name])

    def get_var_units(self, name):
        return NotImplementedError

    def get_var_itemsize(self, name):
        return NotImplementedError

    def get_var_nbytes(self, name):
        return NotImplementedError

    def get_var_location(self, name):
        return NotImplementedError

    def get_var_grid(self, name):
        return NotImplementedError

    def get_grid_rank(self, grid):
        return NotImplementedError

    def get_grid_size(self, grid):
        return NotImplementedError

    def get_grid_type(self, grid):
        return NotImplementedError

    def get_grid_shape(self, grid, shape):
        return NotImplementedError

    def get_grid_spacing(self, grid, spacing):
        return NotImplementedError

    def get_grid_origin(self, grid, origin):
        return NotImplementedError

    def get_grid_node_count(self, grid):
        return NotImplementedError

    def get_grid_edge_count(self, grid):
        return NotImplementedError

    def get_grid_face_count(self, grid):
        return NotImplementedError

    def get_grid_x(self, grid, x):
        return NotImplementedError

    def get_grid_y(self, grid, y):
        return NotImplementedError

    def get_grid_z(self, grid, z):
        return NotImplementedError

    def get_grid_edge_nodes(self, grid, edge_nodes):
        return NotImplementedError

    def get_grid_face_edges(self, grid, face_edges):
        return NotImplementedError

    def get_grid_face_nodes(self, grid, face_nodes):
        return NotImplementedError

    def get_grid_nodes_per_face(self, grid, nodes_per_face):
        return NotImplementedError

    def get_value(self, name, dest):
        self._validate_output_name(name)
        dest[:] = self.output_var_store[name]
        return dest

    def get_value_ptr(self, name):
        self._validate_output_name(name)
        return self.output_var_store[name]

    def get_value_at_indices(self, name, dest, inds):
        return NotImplementedError

    def set_value(self, name, src):
        self._validate_input_name(name)
        self.input_var_store[name] = src

    def set_value_at_indices(self, name, inds, src):
        return NotImplementedError

    @staticmethod
    def _run_async(coro):
        try:
            asyncio.get_running_loop()
        except RuntimeError:
            return asyncio.run(coro)

        result = {}
        error = {}
        def runner():
            try:
                result["value"] = asyncio.run(coro)
            except BaseException as exc:
                error["value"] = exc

        thread = threading.Thread(target=runner)
        thread.start()
        thread.join()
        if error:
            raise error["value"]
        return result["value"]

    def _require_initialized(self):
        if not getattr(self, "_initialized", False):
            raise RuntimeError("BmiKF has not been initialized.")

    def _validate_name(self, name):
        if name not in self.input_var_store and name not in self.output_var_store:
            raise KeyError(f"Unknown BMI variable: {name}")

    def _validate_input_name(self, name):
        if name not in self.input_var_store:
            raise KeyError(f"Unknown BMI input variable: {name}")

    def _validate_output_name(self, name):
        if name not in self.output_var_store:
            raise KeyError(f"Unknown BMI output variable: {name}")


BmiTxFastHydrology = bmi_kf