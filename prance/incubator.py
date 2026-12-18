import logging 
import os 
import numpy as np 
import pandas as pd
import json

from pyhamilton import HamiltonInterface, Plate96, HamiltonError

from pyhamilton import (hhs_create_usb_device, hhs_get_shaker_speed, hhs_get_temp_param, hhs_get_temp, hhs_get_temp_state, hhs_send_firmware_cmd,
            hhs_set_plate_lock, hhs_stop_all_shakers, hhs_set_shaker_param, 
            hhs_set_simulation, hhs_set_temp_param, hhs_set_usb_trace, hhs_start_all_shaker,
            hhs_start_all_shaker_timed, hhs_start_shaker, hhs_start_shaker_timed, hhs_start_temp_ctrl,
            hhs_stop_shaker, hhs_stop_temp_ctrl, hhs_terminate, hhs_wait_for_shaker, hhs_wait_for_temp_ctrl,
            SHAKER_DIRECTION_CLOCKWISE, SHAKER_DIRECTION_COUNTERCLOCKWISE)

from pathlib import Path
import prance.pipetting as pipetting 
from .plate_reader import PlateReader
from .plate_storage import PlateStorage
from .hamilton import Hamilton


logger = logging.getLogger('spcas9ps')


def calculate_dilution(measured_od, target_od, src_well_volume, dest_well_volume, max_dilution_factor):
    """ 
    Calculates how much to dilute a sample so that every well has target OD. 
    
    returns:
        dilution: as fraction of final volume to achieve the target OD.
    """
    assert target_od > 0
    dilution = target_od / measured_od
    # clip to make sure we dilution rate is possible
    dilution = np.clip(dilution, (1.0 - max_dilution_factor), 1.0)
    # make sure that dest_well_volume * dilution <= src_well_volume
    dilution = np.minimum(dilution, src_well_volume / dest_well_volume)
    # make sure that src_well_volume * dilution <= dest_well_volume
    dilution = np.minimum(dilution, dest_well_volume / src_well_volume)
    dilution_volume = dilution * dest_well_volume
    return dilution, dilution_volume


class GrowthRateController: 

    def __init__(self, init_growth_rate):
        self._total_dilution_log = 0
        self._init_growth_rate = init_growth_rate 
        self._current_growth_rate = init_growth_rate
        self._dilution_round = None
        self._last_measurement_round = None
        self._last_measurement_od = None 

    def record_dilution(self, rnd, dilution):
        assert self._dilution_round is None or rnd == self._dilution_round + 1
        current_dilution_log = np.log(dilution)
        self._total_dilution_log += current_dilution_log  
        self._dilution_round = rnd

    def record_od_and_update_growth_rate(self, round, od):
        """Record a new OD measurement and update the growth rate estimate based on that."""
        if self._last_measurement_round is not None: 
            od_log = np.log(od)
            last_od_log = np.log(self._last_measurement_od)
            num_rounds = round - self._last_measurement_round
            gr_log = 1 / num_rounds * (od_log - last_od_log - self._total_dilution_log)
            self._current_growth_rate = np.exp(gr_log.stack().median())
        else:
            self._current_growth_rate = self._init_growth_rate
        self._last_measurement_round = round
        self._last_measurement_od = od
        self._total_dilution_log = 0 
        return self._current_growth_rate

    def current_growth_rate(self): 
        """Get current growht rate estimate. 
        
        Note: growth rate is the same for all wells, computed as average over the plate.
        """
        return self._current_growth_rate

 
class HeaterShaker:

    def __init__(self, ham: HamiltonInterface, hhs_pos: int, container):
        self._ham = ham 
        self._container = container 
        self._rpm = None
        self._hhs = hhs_create_usb_device(ham, used_node=hhs_pos) # TODO: handle errors
        rotation_direction = SHAKER_DIRECTION_CLOCKWISE if hhs_pos % 2 == 0 else SHAKER_DIRECTION_COUNTERCLOCKWISE 
        hhs_set_shaker_param(ham, self._hhs, shaking_direction=rotation_direction)
        
    def set_temp(self, temp):
        hhs_start_temp_ctrl(self._ham, self._hhs, temp, wait_for_temp_reached=0)
    
    def loc(self): 
        return self._container

    def start_shaking(self, rpm):
        self._rpm = rpm
        hhs_start_shaker(self._ham, self._hhs, rpm)

    def stop_shaking(self):
        hhs_stop_shaker(self._ham, self._hhs)
    
    def pause(self, unlock=True): 
        self.stop_shaking()
        if not unlock:
            hhs_set_plate_lock(self._ham, self._hhs, 1)
    
    def resume(self): 
        assert self._rpm is not None 
        self.start_shaking(self._rpm)


class IncubatorPipettor:

    def __init__(self, ham: Hamilton, hhs: HeaterShaker, medium_pos, waste_pos, inc_tips, 
                 med_tips, config, prefix=''):
        self._ham = ham
        self._hhs = hhs
        self._medium_pos = medium_pos
        self._waste_pos = waste_pos
        self._inc_tips = inc_tips
        self._med_tips = med_tips
        self._config = config
        self._prefix = prefix

    def dilute(self, current_well_volume, bact_target_volume):
        self._hhs.pause(unlock=False)
        pipetting.pipette_dilution(self._ham, self._hhs.loc(), current_well_volume, bact_target_volume, 
                                   self._config['incubator_well_volume'], 
                               self._medium_pos, self._waste_pos, self._med_tips, self._inc_tips, self._config['num_cols'], 
                               liq_class_waste=pipetting.liq_class_1ml_waste, 
                               liq_class_med=pipetting.liq_class_1ml_medium)
        self._hhs.resume()

    def take_sample(self, sample_plate):
        self._hhs.pause(unlock=False) 
        lv = pipetting.pipette_sample(self._ham, self._hhs.loc(), sample_plate, self._inc_tips, 
                                      self._config['sample_volume'], self._config['num_cols'], 
                                      pipetting.liq_class_1ml_sample, use_lld=True)
        self._hhs.resume()
        return lv
    
    def fillup(self, measured_lv=None):
        """ Measures liquid level in all incubator wells and fills it up."""
        self._hhs.pause()
        if measured_lv is None:
            measured_lv = pipetting.measure_lv(self._ham, self._hhs.loc(), self._inc_tips,
                                            self._config['num_cols'], pipetting.liq_class_1ml_sample)
        else:
            logger.info(f'{self._prefix}incubator.fillup: Using provided liquid volume')
        
        logger.info(f'{self._prefix}incubator.fillup: Measured volume')
        logger.info(measured_lv)

        fill_up_vol = np.maximum(self._config['incubator_well_volume'] - measured_lv, 0)
        logger.info(f'{self._prefix}incubator.fillup: Fill up volume')
        logger.info(fill_up_vol)
        pipetting.add_media(self._ham, fill_up_vol, self._hhs.loc(), self._medium_pos, self._med_tips, 
                            self._config['num_cols'], pipetting.liq_class_1ml_medium)
        self._hhs.resume()


class IncubatorController:

    def __init__(self, ham: Hamilton, incubator: IncubatorPipettor, growth_controller: GrowthRateController, plate_storage: PlateStorage, 
                 plate_reader: PlateReader, sample_plate: Plate96, temp_plate: Plate96, run_dir:Path, config: dict, prefix=''):
        """
            Create pre-configured incubator controller.
            params:
                temp_plate: deck slot that will be used to temporarily store sample plate, after removing from plate reader.
        """
        self._round = 0
        self._ham = ham
        self._incubator = incubator 
        self._growth_controller = growth_controller
        self._prefix = prefix
        self._plate_storage = plate_storage
        self._sample_plate = sample_plate
        self._temp_plate = temp_plate
        self._plate_reader = plate_reader
        
        # Log folders
        self._run_dir = run_dir
        
        # config
        self._config = config
        
  
    def check(self): 
        # Check plate storage
        self._plate_storage.check()
        # Check that OD measurement works
        self._plate_storage.get_plate(pos_to=self._sample_plate, storage_plate=self._plate_storage.curr_plate_pos())
        self._plate_reader.read_od(self._config['od_reader_config'], 
                                   plate_type=self._config['sample_plate_type'], 
                                   sample_vol=self._config['sample_volume'])
        self._plate_storage.store_plate(pos_from=self._sample_plate, storage_pos=self._plate_storage.curr_plate_pos())

    def maintain_od(self, measure_od=True):
        """ Maintains incubator optical density (OD) at the target level.

            If current_od_and_lh is not provided, it's either measured (if measure_od is True) or extrapolated from the last measurement.
        """
        logger.info(f'{self._prefix}incubator.maintain_od: round {self._round}')
        
        self._round_dir = self._run_dir / f'round{self._round:03d}'
        self._round_dir.mkdir(parents=True, exist_ok=True)
        
        current_od, current_well_volume, current_growth_rate = self.current_od_lv_gr(measure_od)
        self._config['growth_factor'] = current_growth_rate
        with open(self._round_dir / f'{self._prefix}config.json', 'w') as f:
            json.dump(self._config, f)
        
        target_od = self._config['target_od'] / current_growth_rate
        logger.info(f'{self._prefix}incubator.maintain_od: Target OD (after dilution)')
        logger.info(target_od)
        dilution, dil_volume = calculate_dilution(current_od, target_od=target_od,  
                                      max_dilution_factor=self._config['max_dilution_factor'],
                                       dest_well_volume=self._config['incubator_well_volume'], src_well_volume=current_well_volume)
        logger.debug(f'{self._prefix}incubator.maintain_od: Effective dilution')
        logger.debug(dilution)
        dilution.to_csv(self._round_dir / f'{self._prefix}dil.csv')
        
        
        self._incubator.dilute(current_well_volume, dil_volume) 
        self._growth_controller.record_dilution(self._round, dilution)
        
        # Since we're clipping the dilution volume, target OD might not be reached
        self.last_od = dilution * current_od  
        logger.info(f'{self._prefix}incubator.maintain_od: OD after dilution')
        logger.info(self.last_od)  
        
        self._round += 1
        return current_od
 
    def current_od_lv_gr(self, measure_od):
        if measure_od:
            logger.info(f'{self._prefix}incubator.maintain_od: Taking a sample to measure OD')
            current_od, current_lv = self.measure_lv_and_od()
            logger.info(f'{self._prefix}incubator.maintain_od: Measured OD')
            logger.info(current_od)
            logger.info(f'{self._prefix}incubator.maintain_od: Measured liquid volume')
            logger.info(current_lv)
            current_well_volume = current_lv
            growth_rate = self._growth_controller.record_od_and_update_growth_rate(self._round, current_od)
            logger.info(f'{self._prefix}incubator.maintain_od: estimated growth rate = {growth_rate:.2f}')
        else: 
            current_od, current_well_volume = self.estimate_lv_and_od()
            logger.info(f'{self._prefix}incubator.maintain_od: Extrapolating OD from the last reading.')
            growth_rate = self._growth_controller.current_growth_rate()
            logger.info(f'{self._prefix}incubator.maintain_od: estiamte growth rate = {growth_rate:.2f}')
        return current_od, current_well_volume, growth_rate
    
    def estimate_lv_and_od(self): 
        """ Estimates current OD based on the last OD and the approximate growth rate"""
        
        estimated_od = self.last_od * self._config['growth_factor']
        logger.info(f'{self._prefix}incubator.maintain_od: Estimated OD')
        logger.info(estimated_od)
        estimated_lv  = self._ham.liquid_tracker_get_plate_lv(self._incubator._hhs.loc()).iloc[:, :self._config['num_cols']]
        logger.info(f'{self._prefix}incubator.maintain_od: Estimated liquid volume')
        logger.info(estimated_lv)
        return  estimated_od, estimated_lv 
   
    def measure_lv_and_od(self): 
        """ Measured OD and liquid volume of the incubator."""
        self._plate_storage.get_plate(self._sample_plate)
        measured_lv = self._incubator.take_sample(self._sample_plate)
        measured_lv.to_csv(self._round_dir / f'{self._prefix}lv_measured.csv')
        expected_lv = self._ham.liquid_tracker_get_plate_lv(self._incubator._hhs.loc()).iloc[:, :self._config['num_cols']]
        expected_lv.to_csv(self._round_dir / f'{self._prefix}lv_expected.csv')
        self._ham.liquid_tracker_init(self._incubator._hhs.loc(), measured_lv)
        measured_od = self.measure_sample_od()
        stored_pos = self._plate_storage.store_plate(self._temp_plate)
        logger.info(f'{self._prefix}incubator.measure_lv_and_od: Measured sample stored at {stored_pos}')
        
        return measured_od, measured_lv
    
    def measure_sample_od(self): 
        self._plate_reader.take_plate(self._sample_plate)
        od_path = self._round_dir / f'{self._prefix}od.csv'
        measurement = self._plate_reader.read_od(self._config['od_reader_config'], 
                                                 plate_type=self._config['sample_plate_type'], 
                                                 sample_vol=self._config['sample_volume'])
        measurement = measurement.iloc[:, :self._config['num_cols']]
        measurement.to_csv(od_path)
        self._plate_reader.return_plate(self._temp_plate)
        return measurement
