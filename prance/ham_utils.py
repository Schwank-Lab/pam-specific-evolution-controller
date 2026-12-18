import numpy as np 
import time
from datetime import datetime, timedelta
import logging
import logging.config
from pathlib import Path
from datetime import datetime
import json


import pandas as pd

def set_plate_axes(df: pd.DataFrame):
    """ Given a dataframe representing a multiwell plate, set axes to be proper plate axes"""
    df.columns = range(1, len(df.columns)+1)
    df.index = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    return df 

def create_plate(values):
    """ Creates a properly labelled multiwell plate from raw values. """
    df = pd.DataFrame(values)
    return set_plate_axes(df)

def create_constant_plate(vol, num_cols):
    return create_plate(pd.DataFrame([[vol]*num_cols]*8))
                        
def seconds_to_hms(seconds):
    hours, remainder = divmod(seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    return f"{int(hours):02d}:{int(minutes):02d}:{int(seconds):02d}"

def future_date(seconds):
    current_datetime = datetime.now()
    new_datetime = current_datetime + timedelta(seconds=seconds)
    return new_datetime

class Timer:
    def __init__(self):
        self.start_time = None
        self.stop_time = None

    def start(self):
        self.start_time = time.perf_counter()

    def stop(self):
        if self.start_time is None:
            raise ValueError("Timer has not been started yet")
        self.stop_time = time.perf_counter()

    def elapsed_time_sec(self):
        if self.start_time is None:
            raise ValueError("Timer has not been started yet")
        if self.stop_time is None:
            raise ValueError("Timer has not been stopped yet")
        elapsed = self.stop_time - self.start_time
        return elapsed
    

class TipRack:
    
    def __init__(self, racks, start_col=0, start_row=0, start_rack=0, state_file=None): 
        self._racks = racks
        self._state_file = state_file
        if state_file is not None: 
            self._restore_state()
        else:
            self._curr_rack = start_rack
            self._curr_pos = start_col*8 + start_row  

    def _restore_state(self):
        p = Path(self._state_file)
        if not p.exists():
            p.parent.mkdir(exist_ok=True, parents=True)
            self._curr_rack = 0
            self._curr_pos = 0
            return 
        with open(self._state_file, 'r') as f:
            state = json.load(f)
            self._curr_rack = state['curr_rack']
            self._curr_pos = state['curr_pos']
    
    def _store_state(self): 
        if self._state_file is None:
            return
        with open(self._state_file, 'w') as f:
            json.dump({'curr_rack': self._curr_rack, 'curr_pos': self._curr_pos}, f)
        
    def next_tip(self, update_state=True): 
        if self._curr_rack >= len(self._racks):
            raise ValueError(f'No more tips present in racks {self}')
        tip_pos = self._racks[self._curr_rack], self._curr_pos
        self._curr_pos = self._curr_pos + 1
        if self._curr_pos == 8*12:
            self._curr_rack = self._curr_rack + 1
            self._curr_pos = 0
        if update_state: 
            self._store_state()
        return tip_pos
    
    def next_tips(self, count):
        tips =  [self.next_tip(update_state=False) for _ in range(count)]
        self._store_state()
        return tips
    
    def count_tips(self):
        return (len(self._racks) - self._curr_rack)*96 + 96 - self._curr_pos
                
    def __str__(self):
        return '['+ ''.join(str(r) for r in self._racks) + ']'
        

def configure_logging(testing=False, run_dir=None):
    runs = 'test_runs' if testing else 'runs'
    if run_dir is None: 
        run_dir = Path(__file__).parent.parent / runs /  datetime.now().strftime('%y%m%d_%H%M')
        run_dir.mkdir(exist_ok=True, parents=True) 
    spcas9ps_info_log_file = run_dir/ 'spcas9ps-INFO.log'
    spcas9ps_debug_log_file = run_dir / 'spcas9ps-DEBUG.log'
    all_info_log_file = run_dir/ 'all-INFO.log'
    all_debug_log_file = run_dir / 'all-DEBUG.log'
    
    LOGGING_CONFIG = {
    'version': 1,
    'disable_existing_loggers': False,
    'formatters': {
        'standard': {
            'format': '%(asctime)s [%(levelname)s] (%(name)s.%(funcName)s): %(message)s'
        },
    },
    'handlers': {
        'all_info_file_handler': {
            'class': 'logging.FileHandler',
            'level': 'INFO',
            'formatter': 'standard',
            'filename': str(all_info_log_file),
            'mode': 'a',
        },
        'all_debug_file_handler': {
            'class': 'logging.FileHandler',
            'level': 'DEBUG',
            'formatter': 'standard',
            'filename': str(all_debug_log_file),
            'mode': 'a',
        },
        'spcas9ps_info_file_handler': {
            'class': 'logging.FileHandler',
            'level': 'INFO',
            'formatter': 'standard',
            'filename': str(spcas9ps_info_log_file),
            'mode': 'a',
        },
        'spcas9ps_debug_file_handler': {
            'class': 'logging.FileHandler',
            'level': 'DEBUG',
            'formatter': 'standard',
            'filename': str(spcas9ps_debug_log_file),
            'mode': 'a',
        },
    },
    'loggers': {
        'spcas9ps': {
            'handlers': ['spcas9ps_info_file_handler', 'spcas9ps_debug_file_handler'],
            'level': 'DEBUG',
            'propagate': True
        },
        '': {
            'handlers': ['all_info_file_handler', 'all_debug_file_handler'],
            'level': 'DEBUG',
            'propagate': True
        }
    }
    }
    logging.config.dictConfig(LOGGING_CONFIG)
    return run_dir
