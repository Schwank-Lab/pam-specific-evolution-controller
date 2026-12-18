import numpy as np
import pandas as pd
import json

from pyhamilton import (initialize, tip_pick_up, tip_eject, assert_parallel_nones, aspirate, dispense, tightness_check, tip_pick_up_96, 
                        tip_eject_96, aspirate_96, dispense_96, move_sequence, tilt_module_initialize, tilt_module_move, 
                        get_plate_gripper_seq, move_plate_gripper_seq, place_plate_gripper_seq, move_plate_gripper)

from pyhamilton import oemerr

from pyhamilton import HamiltonInterface, HamiltonError, HamiltonResponse

from pyhamilton import ASPIRATE

import prance.ham_utils as ham_utils 
from .ham_utils import TipRack
import logging 
logger = logging.getLogger('spcas9ps')


def convert_h_to_v(h):
    """ Converts measured liquid height to liquid volume."""
    vol =  1050*(h) + 25
    return np.maximum(vol, 0)


def convert_v_to_h(v):
    """ Converts liquid volume to liquid height."""
    h = (v - 25) / 1050
    return np.maximum(h, 0)

class LiquidTracker:

    def __init__(self):
        self._lvs = {}

    
    def init_plate(self, plate, init_vol):
        """ Sets liquid volume for the plate. 
        
        Args:
            plate: a Plate object or a list of positions.
            init_vol: a DataFrame of initial volumes or a single value.
                note: if init_vol is a dataframe with fewer columns than the plate, only the first columns of the plate will be initialized.
        """
        if isinstance(plate, list):
            self._init_poss(plate, init_vol)
            return
        # TODO: this is pretty bad, I should create plates class with an arbitrary number of columns
        if not isinstance(init_vol, pd.DataFrame):
            init_vol = pd.DataFrame(np.full(shape=plate.size, fill_value=init_vol))
        for col in range(len(init_vol.columns)):
            self._init_poss(plate[:, col], init_vol.iloc[:, col])
            
    def _init_poss(self, poss, init_vol):
        if isinstance(init_vol, int) or isinstance(init_vol, float):
            init_vol = [init_vol] * len(poss)
        for pos, vol in zip(poss, init_vol):
            self._lvs[pos] = vol
        

    def record_aspirate(self, pos_tuples, vols):
        for pos_tuple, vol in zip(pos_tuples, vols):
            if pos_tuple not in self._lvs:
                raise ValueError(f'Position {pos_tuple} not initialized')
            self._lvs[pos_tuple] -= vol

    def record_dispense(self, pos_tuples, vols):
        for pos_tuple, vol in zip(pos_tuples, vols):
            if pos_tuple not in self._lvs:
                raise ValueError(f'Position {pos_tuple} not initialized')
            self._lvs[pos_tuple] += vol 

    def get_lv(self, pos_tuples): 
        for pos in pos_tuples:
            if pos not in self._lvs:
                raise ValueError(f'Position {pos} not initialized')
        return [self._lvs[pos_tuple] for pos_tuple in pos_tuples]
    
    def get_plate_lv(self, plate):
        lvs = np.zeros(shape=plate.size)
        for col in range(plate.columns):
            lvs[:, col] = self.get_lv(plate[:, col])
        return ham_utils.create_plate(lvs)


class Hamilton:
    def __init__(self, ham: HamiltonInterface, liquid_tracker:LiquidTracker = LiquidTracker(), simulate=False):
        self.ham = ham
        self._liquid_tracker = liquid_tracker
        self._simulate = simulate
        self._error_handlers = {}

    def register_error_handler(self, err_type, handler):
        if err_type in self._error_handlers:
            raise ValueError(f'Error handler for {err_type} already registered')
        self._error_handlers[err_type] = handler

    def _handle_error(self, err, *args, **kwargs): 
        if err.__class__ in self._error_handlers:
            return self._error_handlers[err.__class__].handle(self, err, *args, **kwargs)
        else:
            raise err
        
    def liquid_tracker_enabled(self):
        return self._liquid_tracker != None

    def liquid_tracker_init(self, plate, init_vol):
        if self._liquid_tracker is None:
            raise ValueError('Liquid tracking not enabled')
        self._liquid_tracker.init_plate(plate, init_vol)

    def liquid_tracker_get_lv(self, pos_tuples):
        if self._liquid_tracker is None:
            raise ValueError('Liquid tracking not enabled')
        return self._liquid_tracker.get_lv(pos_tuples)

    def liquid_tracker_get_plate_lv(self, plate):
        if self._liquid_tracker is None:
            raise ValueError('Liquid tracking not enabled')
        return self._liquid_tracker.get_plate_lv(plate)
    
    def initialize(self, asynch=False):
        return initialize(self.ham, asynch)
    
    def tip_pick_up(self, pos_tuples, **more_options):
        """ Returns positions of picked up tips."""
        try: 
            tip_pick_up(self.ham, pos_tuples, **more_options)
        except oemerr.HamiltonError as err:
            return self._handle_error(err, pos_tuples, **more_options)
        return pos_tuples

    def tip_eject(self, pos_tuples=None, **more_options):
        return tip_eject(self.ham, pos_tuples, **more_options)

    def assert_parallel_nones(self, list1, list2):
        return assert_parallel_nones(list1, list2)

    def aspirate(self, pos_tuples, vols, **more_options):
        """ Aspirates, returns liquid volume **before** aspiration."""
        try: 
            lvs = aspirate(self.ham, pos_tuples, vols, **more_options)
            lvs = convert_h_to_v(np.array(lvs))
            if self._simulate:
                lvs = [500] * len(pos_tuples) # TODO: make this more smart.
            if self._liquid_tracker is not None:
                self._liquid_tracker.record_aspirate(pos_tuples, vols)
            return lvs
        except oemerr.HamiltonError as err:
            return self._handle_error(err, pos_tuples, vols, **more_options)

    def dispense(self, pos_tuples, vols, **more_options):
        if self._liquid_tracker is not None:
            self._liquid_tracker.record_dispense(pos_tuples, vols)
        return dispense(self.ham, pos_tuples, vols, **more_options)

    def tightness_check(self, timeout=300, **more_options):
        return tightness_check(self.ham, timeout, **more_options)

    def tip_pick_up_96(self, tip96, **more_options):
        return tip_pick_up_96(self.ham, tip96, **more_options)

    def tip_eject_96(self, tip96=None, **more_options):
        return tip_eject_96(self.ham, tip96, **more_options)

    def aspirate_96(self, plate96, vol, **more_options):
        if self._liquid_tracker is not None:
            raise ValueError('Liquid tracking not enabled')
        return aspirate_96(self.ham, plate96, vol, **more_options)

    def dispense_96(self, plate96, vol, **more_options):
        if self._liquid_tracker is not None:
            raise ValueError('Liquid tracking not enabled')
        return dispense_96(self.ham, plate96, vol, **more_options)

    def move_sequence(self, sequence, xDisplacement=0, yDisplacement=0, zDisplacement=0):
        return move_sequence(self.ham, sequence, xDisplacement, yDisplacement, zDisplacement)

    def tilt_module_initialize(self, module_name, comport, trace_level, simulate):
        return tilt_module_initialize(self.ham, module_name, comport, trace_level, simulate)

    def tilt_module_move(self, module_name, angle):
        return tilt_module_move(self.ham, module_name, angle)

    def get_plate_gripper_seq(self, source_plate_seq, tool_sequence, lid=False, **more_options):
        return get_plate_gripper_seq(self.ham, source_plate_seq, tool_sequence, lid, **more_options)

    def move_plate_gripper_seq(self, dest_plate_seq, **more_options):
        return move_plate_gripper_seq(self.ham, dest_plate_seq, **more_options)

    def place_plate_gripper_seq(self, dest_plate_seq, tool_sequence, **more_options):
        return place_plate_gripper_seq(self.ham, dest_plate_seq, tool_sequence, **more_options)

    def move_plate_gripper(self, dest_poss, **more_options):
        return move_plate_gripper(self.ham, dest_poss, **more_options)


class HamiltonErrorHandler:

    def handle(self, ham: Hamilton, error: oemerr.HamiltonError, *args, **kwargs):
        raise NotImplementedError()
    

class NoTipHandler(HamiltonErrorHandler): 
    
    def __init__(self, backup_tips: TipRack):
        self._backup_tips = backup_tips

    def handle(self, ham: Hamilton, error: oemerr.NoTipError, pos_tuples, **kwargs):
        logger.exception("Handling NoTipError")
        logger.info("Using backup tips")
        ham.tip_eject()
        # TODO: from the error decode which position are missingtips
        backup_tips = self._backup_tips.next_tips(len(pos_tuples)) 
        # TODO: this will crash if backup tips have a different size than original tips. 
        ham.tip_pick_up(backup_tips, **kwargs)
        return backup_tips
    

class InsufficientLiquidHandler(HamiltonErrorHandler): 

    def handle(self, ham: Hamilton, error: oemerr.InsufficientLiquidError, pos_tuples, vols, **kwargs):
        logger.exception("Handling InsufficientLiquidError")
        logger.info("Re-trying aspiration without lld detection")
        if not ham.liquid_tracker_enabled():
            raise ValueError('Cannot handle InsufficientLiquidError with liquid tracking not enabled')
        kwargs['capacitiveLLD'] = 0
        kwargs['liquidFollowing'] = 0
        #ham.dispense(pos_tuples, vols, liquidClass=kwargs['liquidClass'])
        ham.aspirate(pos_tuples, vols, **kwargs)
        return ham.liquid_tracker_get_lv(pos_tuples)




class TestHamiltonInterface: 
    """Stands in for the robot in tests: accepts every command and answers with fixed responses."""
    __test__ = False

    DEFAULT_RESPONSE = HamiltonResponse(return_data=[0])

    
    def __init__(self, liquid_level=[0.3]*8):
        self._response_dict = {
            ASPIRATE.cmd_name: HamiltonResponse(raw=json.dumps(
            {'step-return3': ';'.join([str(x) for x in liquid_level])})),
        }
        logger.info('TestHamiltonInterface#init')
        logger.info(self._response_dict)
        

    def send_command(self, template=None, block_until_sent=False, *args, **cmd_dict):
        # logger.debug(f'TestHamiltonInterface#send_command: {cmd_dict}')
        return template.cmd_name if template is not None else cmd_dict['command']
    
    def wait_on_response(self, id, timeout=60, raise_first_exception=False, return_data=None):
        # logger.debug(f'TestHamiltonInterface#wait_on_response: {id}')
        return self._response_dict.get(id, self.DEFAULT_RESPONSE)
    
    def __enter__(self):
        logger.info('TestHamiltonInterface#enter')
        return self

    def __exit__(self, type, value, tb):
        logger.info('TestHamiltonInterface#exit')
