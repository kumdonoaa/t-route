import pandas as pd
import numpy as np
import yaml
import time

from nwm_routing.log_level_set import log_level_set
from troute.config import Config
import nwm_routing.__main__ as tr

from troute.network import bmi_array2df as a2df

class troute_model():

    def __init__(self, bmi_cfg_file):
        """
        Read t-route configuration file and store parameters within model.
        Initialize model start time, time step, and default number of time
        steps (1). Create list of static attributes for segments and waterbodies.
        Parameters
        ----------
        bmi_cfg_file: str
            Configuration file (.yaml) that provides all configuration specific parameters.
        Returns
        -------
        """
        __slots__ = ['_log_parameters', '_preprocessing_parameters', '_supernetwork_parameters', 
                     '_waterbody_parameters', '_compute_parameters', '_forcing_parameters', 
                     '_restart_parameters', '_hybrid_parameters', '_output_parameters', 
                     '_parity_parameters', '_data_assimilation_parameters', '_time', 
                     '_segment_attributes', '_waterbody_attributes', '_network',
                     '_data_assimilation', '_fvd', '_lakeout', '_nudge']
        
        (
            self._log_parameters,
            self._preprocessing_parameters, 
            self._supernetwork_parameters, 
            self._waterbody_parameters, 
            self._compute_parameters, 
            self._forcing_parameters, 
            self._restart_parameters, 
            self._hybrid_parameters, 
            self._output_parameters, 
            self._parity_parameters, 
            self._data_assimilation_parameters,
            self._bmi_parameters,
        ) = _read_config_file(bmi_cfg_file)

        self._run_parameters = {
            'dt': self._forcing_parameters.get('dt'),
            'nts': self._forcing_parameters.get('nts'),
            'cpu_pool': self._compute_parameters.get('cpu_pool')
            }

        self._time = 0.0
        self._time_step = self._forcing_parameters.get('dt')
        self._nts = 1

        self._segment_attributes = ['segment_id','segment_toid','dx','n','ncc','s0','bw','tw',
                                    'twcc','alt','musk','musx','cs']
        self._waterbody_attributes = ['waterbody_id','waterbody_toid','LkArea','LkMxE','OrificeA',
                                      'OrificeC','OrificeE','WeirC','WeirE','WeirL','ifd',
                                      'reservoir_type']
        
        self.showtiming = self._log_parameters.get("showtiming", None)
        if self.showtiming:
            self.task_times = {
                'network_time': 0,
                'forcing_time' : 0,
                'output_time' : 0,
                'run_time' :0,
                'data_assimilation_time' : 0,

            }
        
        self._subnetwork_list = [None, None, None]

        # Lateral inflow table (segments x forcing intervals) and the model time of its
        # first column. Set by preprocess_static_vars(from_files=True) for the whole
        # simulation, or by set_lateral_inflow() from the BMI input. With
        # _qlat_hold_last, the last column is held after the table ends (a BMI input
        # keeps its value until it is set again).
        self._qlat_table = None
        self._qlat_t0 = None
        self._qlat_hold_last = True

        # Output at the end of the last update (see _retrieve_last_output)
        self._last_output = None

        # Off-network upstream segments taken out of the routed network
        # (see _remove_offnetwork_upstreams)
        self._offnetwork_upstreams = []

    
    def preprocess_static_vars(self, values: dict, from_files=False):
        """
        Create the static data structures for the network and data assimilation
        objects. Empty dataframes contining only IDs will be created, as well
        as objects such as connections dictionary.
        ----------
        values: dict
            The static and dynamic values for the model.
        from_files: bool
            False (default, e.g. ngen): initial states, lateral inflow and DA
            observations come through `values`.
            True: they are read from the files in the configuration, as
            nwm_routing.BmiTroute does: initial states from the restart files,
            and the lateral inflow and DA observations for the whole simulation
            (one forcing set). The lateral inflow is put in `values` once, so
            run() takes each update's columns from it by time.
        Returns
        -------
        """
        if self.showtiming:
            network_start_time = time.time()

        if from_files:
            # One forcing set and one DA set for the whole simulation (nts steps).
            # build_forcing_sets splits the forcing files into sets of max_loop_size
            # files, and first replaces qts_subdivisions with the forcing files'
            # interval / dt, so the number of files is not known here: no limit, and
            # check after reading that there is one set.
            self._forcing_parameters['max_loop_size'] = np.iinfo(np.int32).max


        self._network = tr.HYFeaturesNetwork(
            self._supernetwork_parameters,
            waterbody_parameters=self._waterbody_parameters,
            restart_parameters=self._restart_parameters,
            forcing_parameters=self._forcing_parameters,
            data_assimilation_parameters=self._data_assimilation_parameters,
            compute_parameters=self._compute_parameters,
            hybrid_parameters=self._hybrid_parameters,
            preprocessing_parameters=self._preprocessing_parameters,
            output_parameters=self._output_parameters,
            from_files=from_files, value_dict=values,
            bmi_parameters=self._bmi_parameters,)

        # lat/lon of the diffusive domains' tailwaters. AbstractNetwork adds the lat/lon
        # columns (filter_diffusive_nexus_pts) only when there are diffusive domains;
        # otherwise _nexus_latlon is the hydrofabric's nexus layer as read, with no
        # lat/lon, and there are no tailwaters to report.
        nexus_latlon = self._network._nexus_latlon
        if (len(nexus_latlon) > 0) and {'id', 'lat', 'lon'}.issubset(nexus_latlon.columns):
            values['diffusive_tw_ids'] = nexus_latlon.id.values
            values['diffusive_tw_latitude'] = nexus_latlon.lat.values
            values['diffusive_tw_longitude'] = nexus_latlon.lon.values
        else:
            values['diffusive_tw_ids'] = np.empty(0,dtype=np.int32)
            values['diffusive_tw_latitude'] = np.empty(0,dtype=np.float64)
            values['diffusive_tw_longitude'] = np.empty(0,dtype=np.float64)        

        if from_files:
            # Lateral inflow and DA observations from the files in the configuration,
            # read as nwm_routing.BmiTroute does (t-route's own readers).
            run_sets = self._network.build_forcing_sets()
            if len(run_sets) != 1:
                raise ValueError(f"Expected one forcing set for the whole simulation, got {len(run_sets)}.")
            # forcing_parameters is the network's own dict, so qts_subdivisions here and
            # in run() is now the value build_forcing_sets set from the forcing files
            da_sets = tr.hnu.build_da_sets(
                self._data_assimilation_parameters, run_sets, self._network.t0)
            self._network.assemble_forcings(run_sets[0])
            # the whole simulation's lateral inflow, kept in the model (not a BMI
            # variable: a BMI variable holds values at the current time only)
            self._qlat_table = self._network._qlateral
            self._qlat_t0 = self._network.t0
            self._qlat_hold_last = False

            self._data_assimilation = tr.DataAssimilation(
                self._network,
                self._data_assimilation_parameters,
                self._run_parameters,
                self._waterbody_parameters,
                from_files=True,
                value_dict=None,
                da_run=da_sets[0],
            )
        else:
            # Create data assimilation object with IDs but no dynamic variables yet.
            # Dynamic variables will be assigned during 'run' function. 
            self._data_assimilation = tr.DataAssimilation(
                self._network,
                self._data_assimilation_parameters,
                self._run_parameters,
                self._waterbody_parameters,
                from_files=False,
                value_dict=values,
           )        

        # Off-network upstream segments known now (e.g. set by ngen before the first
        # update) are taken out of the routed network here; IDs set later are taken
        # out in run(), before the update that first uses them.
        self._offnetwork_upstreams = []
        self._remove_offnetwork_upstreams(values['upstream_id'])

        if self.showtiming:
            network_end_time = time.time()
            self.task_times['network_time'] += network_end_time - network_start_time


    def run(self, values: dict, until=300):
        """
        Run this model into the future, updating the state stored in the provided model dict appropriately.
        Note that the model assumes the current values set for input variables are appropriately for the time
        duration of this update (i.e., ``dt``) and do not need to be interpolated any here.
        Parameters
        ----------
        values: dict
            The static and dynamic values for the model.
        dt: int
            The number of seconds into the future to advance the model.
        Returns
        -------
        """
        # Set input data into t-route objects
        # Forcing values:
        if self.showtiming:
            forcing_start_time = time.time()
        # Lateral inflow: the table set by preprocess_static_vars(from_files=True) or
        # set_lateral_inflow(); none set means no lateral inflow
        if self._qlat_table is None:
            self.set_lateral_inflow(np.zeros(0), np.zeros(0, dtype=np.int64))
        self._network._qlateral = self._qlat_table

        depthArray_coastal = values['depthArray_coastal']

        if (len(depthArray_coastal)>0):
            self._depthArray_coastal = depthArray_coastal
            self._timeArray_coastal = values['timeArray_coastal']
            self._nTimes_coastal = values['nTimes_coastal']
            self._stationArray_coastal = values['stationArray_coastal']
            self._nStations_coastal = values['nStations_coastal']
            self._coastal_timeRef = values['coastal_timeRef']

            # Unflatten the actual depth array
            df_depthArray_coastal = a2df._unflatten_array(self._depthArray_coastal,\
                                    self._nTimes_coastal, self._nStations_coastal)
            
            # Decode time axis
            timeAxisName = 'time'

            freqString = 'None'
            df_withTimes_coastal = a2df._time_retrieve_from_arrays(\
                        df_depthArray_coastal, self._coastal_timeRef, self._timeArray_coastal, \
                        timeAxisName, freqString)

            # Add station IDs as index
            stationAxisName = 'station_name'
            index = pd.Index(self._stationArray_coastal, name=stationAxisName, dtype=np.int64)

            df_withTimes_coastal.index = (index)

            self._network._coastal_boundary_depth_df = df_withTimes_coastal

        # Off-network upstream segments (see _remove_offnetwork_upstreams): take any
        # new ones out of the routed network now. Their flows for this update
        # (upstream_fvd) are split per segment below, once nts is known.
        self._remove_offnetwork_upstreams(values['upstream_id'])

        if self.showtiming:
            forcing_end_time = time.time()
            self.task_times['forcing_time'] += forcing_end_time - forcing_start_time

        # Trim the time-extent of the streamflow_da usgs_df
        # what happens if there are timeslice files missing on the front-end? 
        # if the first column is some timestamp greater than t0, then this will throw
        # an error. Need to think through this more. 
        if not self._data_assimilation.usgs_df.empty:
            self._data_assimilation._usgs_df = self._data_assimilation.usgs_df.loc[:,self._network.t0:]
        
        if self.showtiming:
            DA_end_time = time.time()
            self.task_times['data_assimilation_time'] += DA_end_time - forcing_end_time

        # Adjust number of steps based on user input
        nts = int(until/self._time_step)
        if nts < 1:
            raise ValueError(f"until ({until} s) is shorter than one time step ({self._time_step} s).")

        # Flows of the off-network upstream segments for this update, as nwm_route
        # takes them: {segment ID: {"results": flat [q, v, d, q, v, d, ...]}}
        flowveldepth_interorder = _offnetwork_upstream_results(
            values['upstream_id'], values['upstream_fvd'], nts)

        # Lateral inflow for exactly the nts steps from the current t0: one column per
        # routing step, taken from the forcing column (qts_subdivisions steps each)
        # that holds that step, and routed with qts_subdivisions = 1. This keeps the
        # forcing aligned also when t0 is not at the start of a forcing column.
        qlats_step = _qlateral_for_steps(
            self._network._qlateral, self._qlat_t0, self._network.t0,
            self._time_step, nts, self._forcing_parameters.get('qts_subdivisions', 12), #FIXME
            hold_last=self._qlat_hold_last)        

        # Run routing
        (
            self._run_results,
            self._subnetwork_list
        ) = tr.nwm_route(
            self._network.connections,
            self._network.reverse_network,
            self._network.waterbody_connections,
            self._network._reaches_by_tw,
            self._compute_parameters.get('parallel_compute_method', 'serial'),
            self._compute_parameters.get('compute_kernel'),
            self._compute_parameters.get('subnetwork_target_size'),
            self._compute_parameters.get('cpu_pool'),
            self._network.t0,
            self._time_step,
            nts,
            1,                                           # qts_subdivisions: qlats_step has one column per step
            self._network.independent_networks,
            self._network.dataframe,
            self._network.q0,
            qlats_step,                                  # qlats
            self._data_assimilation.usgs_df,             # trimmed to t0 above
            self._data_assimilation.lastobs_df,
            self._data_assimilation.reservoir_usgs_df,
            self._data_assimilation.reservoir_usgs_param_df,
            self._data_assimilation.reservoir_usace_df,
            self._data_assimilation.reservoir_usace_param_df,
            self._data_assimilation.reservoir_rfc_df,
            self._data_assimilation.reservoir_rfc_param_df,
            self._data_assimilation.great_lakes_df,
            self._data_assimilation.great_lakes_param_df,
            self._network.great_lakes_climatology_df,
            self._data_assimilation.assimilation_parameters,
            self._compute_parameters.get('assume_short_ts', False),
            self._compute_parameters.get('return_courant', False),
            self._network._waterbody_df,
            self._data_assimilation_parameters,
            self._network._waterbody_types_df,
            self._network.waterbody_type_specified,
            self._network.diffusive_network_data,
            self._network.topobathy_df,
            self._network.refactored_diffusive_domain,
            self._network.refactored_reaches,
            self._subnetwork_list,
            self._network.coastal_boundary_depth_df,
            self._network.unrefactored_topobathy_df,
            # optional arguments: by keyword, since firstRun and logFileName come before them
            flowveldepth_interorder=flowveldepth_interorder,
            from_files=False,
            giuh_node=self._compute_parameters.get('giuh_node', False),
        )
        
        # update initial conditions with results output
        self._network.new_q0(self._run_results)


        # update offnetwork_upstream initial conditions
        # new_q0 builds q0 from the routed segments only: the kernel leaves the rows it
        # copied from upstream_fvd out of its results. Without a row in q0, an
        # off-network upstream segment would start the next update with no state
        # (NaN), which matters when the next upstream_fvd has no t0 values. So its
        # state at the end of this update is taken from the last time level of the
        # flows it was given: q, v, d of the last step. It is not routed here, so it
        # has no Muskingum parameters (x0, k0 = 0).
        if flowveldepth_interorder:
            upstream_q0 = pd.DataFrame(
                 [
                    np.r_[np.asarray(vals['results'], dtype=np.float64)[-3:], 0.0, 0.0]
                    for vals in flowveldepth_interorder.values()
                ],
                index=pd.Index(list(flowveldepth_interorder), dtype=np.int64),
                columns=["qd0", "vel0", "depth0", "x0", "k0"],
            )
            self._network._q0 = pd.concat(
                [self._network.q0.drop(upstream_q0.index, errors="ignore"),
                 upstream_q0.reindex(columns=self._network.q0.columns)],
                copy=False,
             ).sort_index()

        self._network.update_waterbody_water_elevation()               

        # update t0
        self._network.new_t0(self._time_step, nts)

        # get reservoir DA initial parameters for next loop iteration
        self._data_assimilation.update_after_compute(self._run_results, self._time_step*nts)

        if self.showtiming:
            run_end_time = time.time()
            self.task_times['run_time'] += run_end_time - DA_end_time
         
        # Create output flowveldepth and lakeout arrays
        self._fvd, self._lakeout = _create_output_dataframes(
            self._run_results,
            nts,
            self._network._waterbody_df,
        )
        values['fvd_results'] = self._fvd.values.flatten()
        values['fvd_index'] = self._fvd.index
        values['lakeout'] = self._lakeout.values.flatten()
        values['lakeout_index'] = self._lakeout.index
        values['q0'] = self._network.q0.values.flatten()
        values['q0_index'] = self._network.q0.index
        values['waterbody_df'] = self._network.waterbody_dataframe.values.flatten()
        values['waterbody_df_index'] = self._network.waterbody_dataframe.index
        lastobs_df = self._data_assimilation.lastobs_df.join(self._network.link_gage_df)
        values['lastobs_df'] = lastobs_df.values.flatten()
        values['lastobs_df_index'] = lastobs_df.index

        nudge = np.concatenate([r[8] for r in self._run_results])[:,-nts:] #[:, -nts:] keeps the last nts columns, so one value per routing step.
        usgs_positions_id = np.concatenate([r[3][0] for r in self._run_results]).astype(int)
        self._nudge = pd.DataFrame(data=nudge, index=usgs_positions_id)
        values['nudging'] = self._nudge.values.flatten()
        values['nudging_ids'] = self._nudge.index
        
        # Get output from final timestep. Kept in the model: the BMI copies it into its
        # output variables (fixed arrays on its grids).
        (q_channel, v_channel, d_channel, i_lake, q_lake, d_lake) = _retrieve_last_output(
            self._run_results, 
            nts, 
            self._network._waterbody_df,)

        self._last_output = {
            'channel_exit_water_x-section__volume_flow_rate': q_channel,
            'channel_water_flow__speed': v_channel,
            'channel_water__mean_depth': d_channel,
            'lake_water~incoming__volume_flow_rate': i_lake,
            'lake_water~outgoing__volume_flow_rate': q_lake,
            'lake_surface__elevation': d_lake,
        }
        
        # update model time
        self._time += self._time_step * nts
        
        if self.showtiming:
            output_end_time = time.time()
            self.task_times['output_time'] += output_end_time - run_end_time

    def _remove_offnetwork_upstreams(self, upstream_ids):
        """
        Take off-network upstream segments out of the network that this model routes.

        An off-network upstream segment is the outlet of another model's domain that
        drains into this one, e.g. a second t-route instance that routes the area
        above. The segment is in this domain's hydrofabric, so it would be routed
        here too; instead its flow, velocity and depth come from the other model
        each update (BMI input upstream_fvd, see _offnetwork_upstream_results), and
        the kernel uses them as the inflow of the segment it drains into.

        To keep the segment from being routed here, it is removed from
          - connections        its downstream link
          - reverse_network    its own list of upstream segments
          - independent_networks[tw]  the reverse network of its tailwater network
          - reaches_by_tw[tw]  the reach it is in (a reach left empty is dropped)
        It stays in the downstream segment's reverse_network list, in the parameter
        table (dataframe) and in q0: compute adds it back to that sub-network as a
        row the kernel fills from the given flows (offnetwork_upstreams in
        compute.py), and needs its parameters and initial state for that.

        upstream_ids  segment IDs. IDs already taken out are skipped, so this can be
                      called before every update with the same IDs.
        """
        network = self._network
        for key in np.asarray(upstream_ids).astype(np.int64).tolist():
            if key in self._offnetwork_upstreams:
                continue                                    # already taken out

            # It must be a segment of this network.
            if key not in network._connections:
                raise ValueError(f"upstream_id {key} is not a segment of this network.")

            # It must be where the other domain enters, i.e. have no upstream
            # segments of its own here: anything above it would otherwise drain into
            # a segment that is not routed, and its water would be lost.
            local_upstreams = list(network._reverse_network.get(key, []))
            if local_upstreams:
                raise ValueError(
                    f"upstream_id {key} has upstream segments in this network "
                    f"{local_upstreams[:5]}: an off-network upstream must be where "
                    f"another domain enters (a headwater here).")

            # Downstream and upstream links of the segment itself.
            del network._connections[key]
            network._reverse_network.pop(key, None)

            # Its entry in the tailwater network(s) and the reaches that hold it. Only
            # the tailwater networks that contain it are changed (the old code deleted
            # it from every one and failed with KeyError / ValueError where it was not).
            for tw in list(network._independent_networks.keys()):
                network._independent_networks[tw].pop(key, None)
                reaches = network._reaches_by_tw.get(tw, [])
                for reach in reaches:
                    if key in reach:
                        reach.remove(key)
                network._reaches_by_tw[tw] = [reach for reach in reaches if len(reach) > 0]

            self._offnetwork_upstreams.append(key)


    def set_lateral_inflow(self, flows, ids):
        """
        Lateral inflow from the BMI input, starting at the current model time.

        flows  1-D: one value per id, for the forcing interval from now; or the
               values of several consecutive intervals, id by id (row by row):
               len(flows) = len(ids) * n_intervals
        ids    location IDs; those that are not segments are ignored, and segments
               without a value get 0
        After the last interval the last values are held, as a BMI input keeps its
        value until it is set again.
        """
        ids = np.asarray(ids).astype(np.int64)
        flows = np.asarray(flows, dtype=np.float64).ravel()
        n_intervals = flows.size // len(ids) if len(ids) > 0 else 1
        if len(ids) > 0 and flows.size != len(ids) * n_intervals:
            raise ValueError(f"land_surface_water_source__volume_flow_rate has {flows.size} values "
                             f"for {len(ids)} locations: expected a multiple of {len(ids)}.")
        segments = self._network.segment_index
        table = pd.DataFrame(0.0, index=segments, columns=range(max(n_intervals, 1)))
        if len(ids) > 0:
            given = pd.DataFrame(flows.reshape(len(ids), n_intervals), index=ids)
            given = given[given.index.isin(segments)]
            table.loc[given.index] = given.to_numpy()
        self._qlat_table = table.sort_index()
        self._qlat_t0 = self._network.t0
        self._qlat_hold_last = True

    def print_timing_summary(self,):
            if self.showtiming:
                print('***************** TIMING SUMMARY *****************')
                print('----------------------------------------')
                total_time = (round(self.task_times['network_time'], 2) + 
                              round(self.task_times['data_assimilation_time'], 2) + 
                              round(self.task_times['forcing_time'], 2) + 
                              round(self.task_times['run_time'], 2) + 
                              round(self.task_times['output_time'], 2)
                              )
                
                print(
                    'Network graph construction:: {} secs, {} %'\
                    .format(
                        round(self.task_times['network_time'],2),
                        round(self.task_times['network_time']/total_time * 100,2)
                    )
                )
                print(
                    'Data assimilation construction:: {} secs, {} %'\
                    .format(
                        round(self.task_times['data_assimilation_time'],2),
                        round(self.task_times['data_assimilation_time']/total_time * 100,2)
                    )
                )
                print(
                    'Forcing array construction: {} secs, {} %'\
                    .format(
                        round(self.task_times['forcing_time'],2),
                        round(self.task_times['forcing_time']/total_time * 100,2)
                    )
                )
                print(
                    'Routing computations: {} secs, {} %'\
                    .format(
                        round(self.task_times['run_time'],2),
                        round(self.task_times['run_time']/total_time * 100,2)
                    )
                )
                print(
                    'Output writing: {} secs, {} %'\
                    .format(
                        round(self.task_times['output_time'],2),
                        round(self.task_times['output_time']/total_time * 100,2)
                    )
                )
                print('----------------------------------------')
                print(f'Total execution time: {total_time} secs')
                    
                
# Utility functions -------
def _read_config_file(custom_input_file): #TODO: Update this function, I dont' think
    # we need all of this for BMI. This was taken directly from t-route model...
    '''
    Read-in data from user-created configuration file.
    
    Arguments
    ---------
    custom_input_file (str): configuration filepath, .yaml
    
    Returns
    -------
    preprocessing_parameters     (dict): Input parameters re preprocessing
    supernetwork_parameters      (dict): Input parameters re network extent
    waterbody_parameters         (dict): Input parameters re waterbodies
    compute_parameters           (dict): Input parameters re computation settings
    forcing_parameters           (dict): Input parameters re model forcings
    restart_parameters           (dict): Input parameters re model restart
    hybrid_parameters            (dict): Input parameters re diffusive wave model
    output_parameters            (dict): Input parameters re output writing
    parity_parameters            (dict): Input parameters re parity assessment
    data_assimilation_parameters (dict): Input parameters re data assimilation

    '''
    with open(custom_input_file) as custom_file:
        data = yaml.load(custom_file, Loader=yaml.SafeLoader)

    troute_configuration = Config(**data)
    config_dict = troute_configuration.dict()

    log_parameters = config_dict.get('log_parameters')
    compute_parameters = config_dict.get('compute_parameters')
    network_topology_parameters = config_dict.get('network_topology_parameters')
    output_parameters = config_dict.get('output_parameters')
    bmi_parameters = config_dict.get('bmi_parameters')

    preprocessing_parameters = network_topology_parameters.get('preprocessing_parameters')
    supernetwork_parameters = network_topology_parameters.get('supernetwork_parameters')
    waterbody_parameters = network_topology_parameters.get('waterbody_parameters')
    forcing_parameters = compute_parameters.get('forcing_parameters')
    restart_parameters = compute_parameters.get('restart_parameters')
    hybrid_parameters = compute_parameters.get('hybrid_parameters')
    parity_parameters = output_parameters.get('wrf_hydro_parity_check')
    data_assimilation_parameters = compute_parameters.get('data_assimilation_parameters')

    # configure python logger
    log_level_set(log_parameters)

    return (
        log_parameters,
        preprocessing_parameters,
        supernetwork_parameters,
        waterbody_parameters,
        compute_parameters,
        forcing_parameters,
        restart_parameters,
        hybrid_parameters,
        output_parameters,
        parity_parameters,
        data_assimilation_parameters,
        bmi_parameters,
    )

def _retrieve_last_output(results, nts, waterbodies_df,):
    """
    Retrieve calculated values for the last timestep.
    ----------
    results: list
        The results from nwm_routing.
    nts: int
        The number of time steps the model was run.
    waterbodies_df: pd.DataFrame
        Dataframe containing waterbody parameters (specifically, IDs stored in index)
    link_lake_crosswalk: dict #TODO: Can we remove this?
        Relates lake ids to outlet link ids.
    Returns
    -------
    q_channel_df: pandas.core.series.Series
        Streamflow rate for each segment
    v_channel_df: pandas.core.series.Series
        Streamflow velocity for each segment
    d_channel_df: pandas.core.series.Series
        Streamflow depth for each segment
    i_lakeout_df: pandas.core.series.Series
        Inflow for each waterbody
    q_lakeout_df: pandas.core.series.Series
        Outflow for each waterbody
    d_lakeout_df: pandas.core.series.Series
        Water elevation for each waterbody
    """
    qvd_columns = pd.MultiIndex.from_product(
        [range(int(nts)), ["q", "v", "d"]]
    ).to_flat_index()

    # Each r is one sub-network's result: r[0] = segment IDs (rows), r[1] = flow,
    # velocity and depth per time level, 3 columns per level (q, v, d).
    # This kernel also returns the t0 level (3*(nts+1) columns); _last_time_levels
    # keeps only the nts routed levels t0+dt ... t0+nts*dt (3*nts columns) so they
    # match qvd_columns. The final step is then taken below with iloc[:, -3/-2/-1].
    flowveldepth = pd.concat(
        [pd.DataFrame(_last_time_levels(r[1], nts), index=r[0], columns=qvd_columns) for r in results], copy=False,
    )
    
    # create waterbody dataframe for output to netcdf file
    i_columns = pd.MultiIndex.from_product(
        [range(int(nts)), ["i"]]
    ).to_flat_index()
    
    wbdy = pd.concat(
        [pd.DataFrame(_last_time_levels(r[6], nts, n_vars=1), index=r[0], columns=i_columns) for r in results],
        copy=False,
    )
    
    wbdy_id_list = waterbodies_df.index.values.tolist()

    i_lakeout_df = wbdy.loc[wbdy_id_list].iloc[:,-1]
    q_lakeout_df = flowveldepth.loc[wbdy_id_list].iloc[:,-3]
    d_lakeout_df = flowveldepth.loc[wbdy_id_list].iloc[:,-1]
    # lakeout = pd.concat([i_df, q_df, d_df], axis=1)
    
    # replace waterbody lake_ids with outlet link ids
    #TODO Update the following line to fit with HyFeatures. Do we need to replace IDs? Or replace
    # waterbody_ids with the downstream segment?
    #flowveldepth = _reindex_lake_to_link_id(flowveldepth, link_lake_crosswalk)
    
    q_channel_df = flowveldepth.iloc[:,-3]
    v_channel_df = flowveldepth.iloc[:,-2]
    d_channel_df = flowveldepth.iloc[:,-1]
    
    segment_ids = flowveldepth.index.values.tolist()

    return q_channel_df, v_channel_df, d_channel_df, i_lakeout_df, q_lakeout_df, d_lakeout_df#, wbdy_id_list, 

def _create_output_dataframes(results, nts, waterbodies_df,):
    """
    Retrieve calculated flowveldepth values and waterbody inflow, outflow, and elevation.
    Parameters
    ----------
    results: list
        The results from nwm_routing.
    nts: int
        The number of time steps the model was run.
    waterbodies_df: pd.DataFrame
        Dataframe containing waterbody parameters (specifically, IDs stored in index)
    Returns
    -------
    flowveldepth: pandas.DataFrame
        Flow, velocity, and depth results
    lakeout: pandas.Dataframe
        Waterbody inflow, outflow, and elevation

    Both include t0: time level 0 is t0 (the initial state of this update), and
    level k is t0 + k*dt, for k = 0 ... nts. The kernel does not return the
    waterbody inflow at t0, so lakeout's inflow at level 0 is NaN.
    """
    n_levels = int(nts) + 1                     # t0, t0+dt, ..., t0+nts*dt
    qvd_columns = pd.MultiIndex.from_product(
        [range(n_levels), ["q", "v", "d"]]
    ).to_flat_index()
    
    flowveldepth = pd.concat(
        [pd.DataFrame(_with_t0_level(r[1], nts), index=r[0], columns=qvd_columns) for r in results], copy=False,
    )
    
    # create waterbody dataframe for output to netcdf file
    i_columns = pd.MultiIndex.from_product(
        [range(n_levels), ["i"]]
    ).to_flat_index()
    
    # r[6]: waterbody inflow at t0 ... t0+nts*dt
    wbdy = pd.concat(
        [pd.DataFrame(_with_t0_level(r[6], nts, n_vars=1), index=r[0], columns=i_columns) for r in results],
        copy=False,
    )
    
    wbdy_id_list = waterbodies_df.index.values.tolist()
    
    i_lakeout_df = wbdy.loc[wbdy_id_list]
    q_lakeout_df = flowveldepth.loc[wbdy_id_list].iloc[:,0::3]
    d_lakeout_df = flowveldepth.loc[wbdy_id_list].iloc[:,2::3]
    lakeout = pd.concat([i_lakeout_df, q_lakeout_df, d_lakeout_df], axis=1)
    
    # segment_ids = flowveldepth.index.values.tolist() #TODO: do we need to return segment ids
    # to keep track of order?

    return flowveldepth, lakeout 


def _last_time_levels(values, nts, n_vars=3):
    """
    Values at t0+dt ... t0+nts*dt (n_vars*nts columns): flow, velocity and depth
    (n_vars=3) or waterbody inflow (n_vars=1). The kernel may also return the
    values at t0 (n_vars*(nts+1) columns); those are dropped.
    """
    return values[:, -n_vars * int(nts):]


def _qlateral_for_steps(qlateral, qlat_t0, t0, dt, nts, qts_subdivisions, hold_last=False):
    """
    Lateral inflow for the nts routing steps that start at t0, one column per step.

    qlateral          lateral inflow table; column j covers
                      qlat_t0 + j*dt*qts_subdivisions ... + dt*qts_subdivisions
    qlat_t0           model time of its first column
    t0, dt, nts       first step, step length [s], number of steps
    qts_subdivisions  routing steps per forcing column
    hold_last         True: steps after the table's end take its last column
                      False: they are an error
    """
    seconds_per_column = dt * qts_subdivisions
    offset = (t0 - qlat_t0).total_seconds()
    columns = [int((offset + k * dt) // seconds_per_column) for k in range(int(nts))]
    if hold_last:
        columns = [min(c, qlateral.shape[1] - 1) for c in columns]

    if columns[0] < 0 or columns[-1] >= qlateral.shape[1]:
        raise ValueError(
            f"Lateral inflow does not cover {nts} step(s) from {t0}: the table has "
            f"{qlateral.shape[1]} column(s) from {qlat_t0}, {seconds_per_column} s each, "
            f"and the steps need columns {columns[0]} to {columns[-1]}.")
    qlats = qlateral.iloc[:, columns]
    qlats.columns = range(len(columns))
    return qlats


def _with_t0_level(values, nts, n_vars=3):
    """
    Values at t0, t0+dt, ..., t0+nts*dt (n_vars*(nts+1) columns), as this kernel
    returns them: flow, velocity and depth (n_vars=3) or waterbody inflow
    (n_vars=1). A kernel that leaves out t0 cannot give the t0 values, so it is
    refused.
    """
    expected = n_vars * (int(nts) + 1)
    if values.shape[1] != expected:
        raise ValueError(
            f"Kernel output has {values.shape[1]} columns; expected {expected} "
            f"(t0 and {nts} step(s) of {n_vars} variable(s)). The routing kernel must return the t0 values.")
    return values


def _offnetwork_upstream_results(upstream_ids, upstream_fvd, nts):
    """
    Split the off-network upstream flows of one update into nwm_route's
    flowveldepth_interorder: {segment ID: {"results": flat array}}.

    upstream_ids  N segment IDs (BMI input upstream_id)
    upstream_fvd  their flow, velocity and depth for this update, segment by
                  segment, each flat by time step [q, v, d, q, v, d, ...]
                  (BMI input upstream_fvd): N * L values, where L is
                    3 * (nts + 1)  with the values at t0 (as this t-route returns them), or
                    3 * nts        without them (t0+dt ... t0+nts*dt)
                  The kernel tells the two apart by the length (mc_reach.pyx).
    nts           number of time steps of this update
    Returns {} when there are no off-network upstreams.
    """
    upstream_ids = np.asarray(upstream_ids).astype(np.int64)
    if upstream_ids.size == 0:
        return {}

    upstream_fvd = np.asarray(upstream_fvd, dtype=np.float64).ravel()
    if upstream_fvd.size % upstream_ids.size != 0:
        raise ValueError(f"upstream_fvd has {upstream_fvd.size} values for {upstream_ids.size} "
                         f"upstream segment(s): expected the same number for each.")
    per_segment = upstream_fvd.size // upstream_ids.size
    allowed = (3 * int(nts), 3 * (int(nts) + 1))
    if per_segment not in allowed:
        raise ValueError(f"upstream_fvd has {per_segment} values per upstream segment; for "
                         f"{nts} step(s) expected {allowed[1]} (with t0) or {allowed[0]} (without).")

    # copy each segment's slice: compute.py adds "position_index" to these dicts
    return {
        uid: {"results": upstream_fvd[i * per_segment:(i + 1) * per_segment].copy()}
        for i, uid in enumerate(upstream_ids.tolist())
    }