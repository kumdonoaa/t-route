"""
Two ways to run t-route + KF through the Interface.

  python test_interface_2.py run      # 1. run(): the t-route YAML's window
  python test_interface_2.py cycle    # 2. run_cycle(): one operational cycle

The t-route YAML is the only configuration file. Its
data_assimilation_parameters.streamflow_da chooses the streamflow DA:
  streamflow_kalman_filter: True  -> t-route + KF (gage_subnetworks.enabled: True)
  streamflow_nudging: True        -> t-route alone, with its own nudging
  both False                      -> t-route alone
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent          # .../Interface
REPO = HERE.parent                              # repository root
sys.path.insert(0, str(HERE))                   # Interface.py, tx_fast_hydrology
from Interface import Interface                 # (Interface.py adds src/ paths itself)

TROUTE_YAML = REPO / "test" / "Texas" / "kf_travis_county.yaml"
OUTPUT_DIR = REPO / "test" / "Texas" / "output"


def with_run():
    """
    1. run(): simulate the window of the t-route YAML, as written there:
         start  restart_parameters.start_datetime   (2022-08-22 02:00), from its restart
         end    start + forcing_parameters.nts * dt (24 * 300 s -> 04:00)
       The KF filters at every time where at least one gage of a sub-model has a
       measurement; t-route routes from the posterior.
    """
    interface = Interface(TROUTE_YAML)

    import pdb; pdb.set_trace()

    print(f"window: {interface._troute_start} -> {interface._troute_end} "
          f"| KF: {interface.kalman_filter} | nudging: {interface.nudging}")

    interface.run()                     # all nts steps, KF where there are measurements
    # interface.run(use_kf=False)       # t-route alone over the same window

    # run_discharge.csv: discharge at every time, on every t-route segment
    # It's the results table, get_results_dataframe(), built from _time_history and _discharge_history:
    # - rows: one per recorded time, from start_datetime to the window's end. With nts: 24, that's 25 rows, 02:00 to 04:00, 
    #         including the end time;
    # - columns: time, then one column per t-route channel segment (flowpath ID), all of t-route's channel grid, 
    #            not only the KF domain;
    # - values: discharge in m³/s, at that time and segment:
    #   - posterior, on reaches of KF sub-models filtered at that time;
    #   - t-route's own discharge, everywhere else;
    #   - empty (NaN), on the flowpaths that stand in for reservoirs (2430581, 2430596). Their release is 
    #     on the lake grid, which isn't recorded.    
    discharge = interface.get_results_dataframe()    # rows = times, columns = segment IDs
    
    # kf_log: Column	    Content
    #            time	    the KF time, t-route's time at that step
    #        filtered	    the sub-models filtered at that time (those with at least one gage measured)
    # no_observations	    the gaged sub-models skipped (no gage measured at that time; P prediction only)
    #      gages_used	    for each filtered sub-model, the gages actually used at that time
    kf_log = interface.get_kf_log()                   # per time: sub-models / gages used

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    discharge.to_csv(OUTPUT_DIR / "run_discharge.csv", index_label="time")
    kf_log.to_csv(OUTPUT_DIR / "run_kf_log.csv", index=False)
    print(discharge.iloc[:, :5])
    print(kf_log.tail())
    return interface


def with_run_cycle():
    """
    2. run_cycle(): one operational cycle at clock time `now` (T). The YAML's
       start_datetime and nts are not used; the cycle sets its own window:
         start  T* = now - lookback_hours, from the restart written at T*
         end    now + forecast_hours
         nts    (lookback_hours + forecast_hours) / dt  (warning if the YAML's differs)
       KF + t-route while there are measurements, then t-route alone; the restart for
       the next cycle (q, k, x and the KF's P) is written at T* + cycle_hours.
       With the test data (restart at 02:00, forcing for 02:00-04:00): now = 03:00,
       1 h lookback, 1 h forecast.
    """
    interface = Interface.run_cycle(
        TROUTE_YAML,
        now="2022-08-22 03:00",
        lookback_hours=1,           # T* = 02:00: needs restart/channel_restart_202208220200
        forecast_hours=1,           # to 04:00 (forcing must cover T* -> now + forecast)
        cycle_hours=1,              # next cycle at 04:00; its restart is written at 03:00
        output_dir=OUTPUT_DIR / "kf_cycles",
        keep_cycle_configs=True,    # keep the cycle's copy of the t-route YAML to check it
    )
    for kind, path in interface.cycle_outputs.items():
        print(f"{kind}: {path}")
    results = pd.read_csv(interface.cycle_outputs["discharge"], index_col=0)
    print(results["phase"].value_counts())     # "kf" steps, then "forecast" steps
    return interface

    # Several cycles in a row (each starts from the restart the previous one wrote);
    # the forcing files must cover every cycle's window:
    # for now in pd.date_range("2022-08-22 03:00", periods=3, freq="1h"):
    #     Interface.run_cycle(TROUTE_YAML, now=now, lookback_hours=1, forecast_hours=1,
    #                         cycle_hours=1, output_dir=OUTPUT_DIR / "kf_cycles")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "run"
    if mode == "run":
        interface = with_run()
    elif mode == "cycle":
        interface = with_run_cycle()
    else:
        sys.exit("usage: python test_interface_2.py [run|cycle]")