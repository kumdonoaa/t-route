import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd
#from Interface import Interface
import copy 
import inspect

HERE = Path(__file__).resolve().parent   # .../ciroh-troute/Interface
REPO = HERE.parent                       # .../ciroh-troute

sys.path.insert(0, str(HERE))                                  # Interface.py, tx_fast_hydrology
sys.path.insert(0, str(REPO / "src" / "troute-nwm" / "src"))   # nwm_routing

from Interface import Interface
from nwm_routing.bmi_troute import BmiTroute
from tx_fast_hydrology.bmi_KF import BmiKF

print(inspect.getfile(BmiTroute))   # .../src/troute-nwm/src/nwm_routing/bmi_troute.py
print(inspect.getfile(BmiKF))       # .../Interface/tx_fast_hydrology/bmi_KF.py

yaml_file_path_troute = "/home/dongha.kim/github/ciroh-troute/test/Texas/kf_travis_county.yaml"
yaml_file_path_KF = "/home/dongha.kim/github/ciroh-troute/Interface/KF_Data/KF.yaml"

import pdb; pdb.set_trace()
interface_with_KF = Interface(yaml_file_path_troute=yaml_file_path_troute, yaml_file_path_KF=yaml_file_path_KF)

import pdb; pdb.set_trace()
interface_with_KF.warmup_with_KF()

interface_with_KF.troute_model.get_current_datetime()

interface_with_KF.forecast_only()

interface_with_KF.get_results_dataframe()

'''
interface_with_KF.troute_model = BmiTroute()
interface_with_KF.KF_model = BmiKF()

interface_with_KF.index_crosswalk_cache = None

interface_with_KF._time_history = []
interface_with_KF._discharge_history = []
interface_with_KF._reach_columns = None

import pdb; pdb.set_trace()
interface_with_KF._initialize_models()
interface_with_KF._verify_compatibility()
'''



