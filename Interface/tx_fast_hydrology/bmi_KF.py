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
from tx_fast_hydrology.muskingum import ModelCollection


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



class bmi_kf:
    """BMI wrapper for the TX fast hydrology model collection with DA."""

    _INPUT_VAR_NAMES = ("k", "x", "prior_discharge")
    _OUTPUT_VAR_NAMES = ("reach_list", "posterior_discharge")

    def load_config(self, config_path="KF.yaml"):
        config = {}
        with open(config_path, "r", encoding="utf-8") as file:
            for line in file:
                if line.strip():
                    key, value = line.split(":", 1)
                    config[key.strip()] = value.strip().strip('"')
        return config

    def load_and_build_inputs(self, config):     
        # -------------------------------------
        #           model_collection
        #--------------------------------------
        # Model layout: the collection Interface built from t-route's gage subnetworks
        # (self.troute_model_collection), otherwise from the JSON file in KF.yaml
        model_collection = getattr(self, "troute_model_collection", None)
        if model_collection is None:
            model_collection = ModelCollection.from_file(config["network_file_path"])

        # test:
        #describe(model_collection, 'bmi_KF')
        dump_model_collection(model_collection, "model_collection_bmi_KF.csv", label="bmi_KF")
        import pdb; pdb.set_trace()
        dt = model_collection.timedelta.seconds
        start_date = config["start_date"]
        end_date = config["end_date"]

        # Every reach of every sub-model (the KF state). AsyncSimulation slices
        # inputs[model.reach_ids] per sub-model, so inputs needs all of them as columns.
        # (Also used by the CSV measurements path below.)
        input_columns = list(
            itertools.chain.from_iterable(
                [model.reach_ids for model in model_collection.models.values()]
            )
        )

        # -------------------------------------
        #           measurements
        #--------------------------------------
        # Measurements: the table Interface built from t-route's usgs_df
        # (self.troute_measurements), otherwise from the CSV files in KF.yaml
        measurements = getattr(self, "troute_measurements", None)
          
        if measurements is None:
            measurements = pd.read_csv(config["measurement_file_path"], index_col=0)
            measurements.index = pd.to_datetime(measurements.index)
            measurements.columns = measurements.columns.astype(str)

            usgs_to_comid = pd.read_csv(config["usgs_to_comid_file_path"], index_col=0)
            usgs_to_comid["gage_id"] = usgs_to_comid["gage_id"].astype(str)
            usgs_to_comid["comid"] = usgs_to_comid["comid"].astype(str)
            usgs_to_comid = usgs_to_comid[usgs_to_comid["comid"].isin(input_columns)]
            usgs_to_comid = pd.Series(
                usgs_to_comid["comid"].values,
                index=usgs_to_comid["gage_id"].values,
            )

            measurements = measurements[usgs_to_comid.index]
            measurements.columns = measurements.columns.map(usgs_to_comid)
            
            # Subset measurements by the specified time window
            measurements = measurements.loc[start_date : end_date]
            measurements = measurements.dropna(axis=1)
            measurements = measurements.loc[:, ~(measurements == 0.0).all(axis=0).values]
            measurements = measurements.loc[:, ~measurements.columns.duplicated()].copy()
            measurements = measurements.resample(f"{dt}s").mean().interpolate().ffill().bfill()
        
        # -------------------------------------
        #               inputs
        #--------------------------------------
        # Coupled to t-route: lateral inflow is not used, so inputs are all zeros on the
        # same time grid as measurements (time step dt and time window), one column per KF reach.
        # Standalone: lateral inflow from the forcing CSV (below).
        inputs = pd.DataFrame(0.0, index=measurements.index.copy(), columns=input_columns)
 
        if not self.coupled_to_troute:
            forcing = pd.read_csv(config["forcing_file_path"], index_col=0)
            streamflow = pd.read_csv(config["streamflow_file_path"], index_col=0)

            forcing.index = pd.to_datetime(forcing.index)
            streamflow.index = pd.to_datetime(streamflow.index)

            # Subset forcing and streamflow by the specified time window
            forcing = forcing.loc[start_date:end_date]
            streamflow = streamflow.loc[start_date:end_date]

            forcing.columns = forcing.columns.astype(str)
            streamflow.columns = streamflow.columns.astype(str)

            input_columns = list(
                itertools.chain.from_iterable(
                    [model.reach_ids for model in model_collection.models.values()]
                )
            )
            inputs = pd.DataFrame(0.0, index=forcing.index.copy(), columns=input_columns)

            for col in inputs.columns:
                if col in forcing.columns:
                    inputs[col] = forcing[col]

            inputs = inputs.resample(f"{dt}s").mean()
            inputs = inputs.interpolate().bfill().ffill()
            assert not inputs.isnull().any().any()

            #TO BE REMOVED: no topological relationship is provided anywhere
            #for downstream_reach, upstream_reach in UPSTREAM_INPUTS.items():
            #    if upstream_reach in streamflow.columns:
            #        inputs[downstream_reach] += streamflow[upstream_reach]
        import pdb; pdb.set_trace()
        return model_collection, measurements, inputs, dt
    
    def prepare_model(self, model_collection, measurements, dt, config):
        import pdb; pdb.set_trace()
        for model in model_collection.models.values():
            model_sites = [
                reach_id for reach_id in model.reach_ids if reach_id in measurements.columns
            ]
            if model_sites:
                basin_measurements = measurements[model_sites]
                Q_cov = 1.0 * np.eye(model.n)
                R_cov = 1.0 * np.eye(basin_measurements.shape[1])
                P_t_init = Q_cov.copy()
                kf = KalmanFilter(model, basin_measurements, Q_cov, R_cov, P_t_init)
                model.bind_callback(kf, key="kf")

        for model in model_collection.models.values():
            outlet = model.startnodes[model.startnodes == model.endnodes].item()
            model.set_transmissive_boundary(outlet)

        timedelta = pd.to_timedelta(dt, unit="s")

        for model_name, model in model_collection.models.items():
            #if running KF conventionally, push back the start time by timedelta
            if not self.coupled_to_troute:
                model.datetime = pd.to_datetime(config["start_date"]) - timedelta
            else:
                model.datetime = pd.to_datetime(config["start_date"])
        return model_collection

    def initialize(self, config_file="KF.yaml"):
        self.config_file = config_file
        self.config = self.load_config(config_file) 
        
        # Parse coupled_to_troute (True = t-route provides domain, time step, observations,
        # K/X and prior discharge through BMI; defaults to False). Old key `with_troute`
        # is still accepted.
        flag = self.config.get("coupled_to_troute", self.config.get("with_troute", "false"))
        self.coupled_to_troute = str(flag).strip().lower() in ["true", "1", "yes", "t"]
        
        (
            self.model_collection,
            self.measurements,
            self.inputs,
            self.dt,
        ) = self.load_and_build_inputs(self.config)
        
        self.model_collection = self.prepare_model(
            self.model_collection,
            self.measurements,
            self.dt,
            self.config
        )
        self.simulation = AsyncSimulation(self.model_collection, self.inputs, coupled_to_troute=self.coupled_to_troute)
        self.outputs_da = None
        self.input_var_store = {name: None for name in self._INPUT_VAR_NAMES}
        self.output_var_store = {name: None for name in self._OUTPUT_VAR_NAMES}

        self._start_datetime = self.model_collection.datetime
        self._start_time = 0.0
        self._current_time = self._start_time
        self._time_step = float(self.model_collection.timedelta.total_seconds())
        self._end_time = float("inf")
        self._initialized = True
        self._sorted_indices = None

    def update(self):
        self.update_until(time_window=self.model_collection.timedelta.total_seconds())

    def update_until(self, time_window):
        self._require_initialized()
        model_timestep = self.model_collection.timedelta.total_seconds()
        if time_window % model_timestep != 0:
            raise ValueError(
                "time_window must be expressible as a multiple of "
                f"model_collection.timedelta. {model_timestep}"
            )

        n_steps = int(time_window / model_timestep)
        for _ in range(n_steps):
            outputs_da = self._run_async(
                self.simulation.simulate()
            )
            self.outputs_da = pd.concat(
                [series for series in outputs_da.values()],
                axis=1,
            )
            self.output_var_store["reach_list"] = self.outputs_da.columns

            #when run with t-route, we need the discharge for the same timestep
            #however, the model_collection's datetime will be updated to be
            #one step in the future
            if not self.coupled_to_troute:
                self.output_var_store["posterior_discharge"] = self.outputs_da.loc[
                    self.model_collection.datetime
                ].values
            else:
                self.output_var_store["posterior_discharge"] = self.outputs_da.loc[
                    self.model_collection.datetime - self.model_collection.timedelta
                ].values

        #sort the reach_list once and apply everytime when updating
        if self._sorted_indices is None:
            self._sorted_indices = np.argsort(self.output_var_store["reach_list"])
            
        self.output_var_store["reach_list"] = self.output_var_store["reach_list"][self._sorted_indices]
        self.output_var_store["posterior_discharge"] = self.output_var_store["posterior_discharge"][self._sorted_indices]

        self._current_time += time_window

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

    def get_current_datetime(self):
        return self.model_collection.datetime
    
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

    def update_k_x_discharge(self, index_crosswalk_cache):
        if self.input_var_store["k"] is None or self.input_var_store["x"] is None or self.input_var_store["prior_discharge"] is None:
            raise ValueError("Cant update the value when one of the input variables is None")
        else:
            for model_name, model in self.model_collection.models.items():
                #the input_var_store stores information according to the
                #sorted reach_ids list. To map it back to how model accepts it
                #index_crosswalk_cache is required
                model.K = self.input_var_store["k"][index_crosswalk_cache[model_name]]
                model.X = self.input_var_store["x"][index_crosswalk_cache[model_name]]
                model.o_next = self.input_var_store["prior_discharge"][index_crosswalk_cache[model_name]]

                #update the msukingum coefficients
                model.compute_muskingum_coeffs(model.K, model.X)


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