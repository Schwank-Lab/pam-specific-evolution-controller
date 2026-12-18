import logging
from pathlib import Path
import pandas as pd
import numpy as np
from abc import abstractmethod
import json

from pyhamilton import (HamiltonInterface,  LayoutManager,
                        Plate96, Plate384, Tip96, initialize, tip_pick_up, tip_eject,
                        aspirate, dispense,  oemerr, resource_list_with_prefix, normal_logging,
                        layout_item)

from .plate_reader import PlateReader
from .plate_storage import PlateStorage
from .incubator import HeaterShaker
import prance.pipetting as pipetting
from .hamilton import Hamilton
import prance.ham_utils as ham_utils


logger = logging.getLogger('spcas9ps')
EVAPORATION_COMPENSATION_VOLUME = 20 # ul, to compensate for evaporation

class LagoonStringency:

    @abstractmethod
    def dilution_rate(self): pass

    def set_round(self, rnd):
        """Called at the start of every PRANCE round; only scheduled stringencies use it."""
        pass

    def to_csv(self, path: Path):
        self.dilution_rate().to_csv(path)


class ConstantStringency(LagoonStringency):
    """ Constant dilution rate across wells. """

    def __init__(self, config: dict):
        dil_rate = config['lagoon_dilution_rate']
        num_cols = config['num_cols']
        self._dilution_rate = ham_utils.create_plate(
            np.full((8, num_cols), dil_rate))

    def dilution_rate(self):
        return self._dilution_rate


class StaticStringency(LagoonStringency):

    def __init__(self, config: dict):
        dil_rate = np.array(config['lagoon_dilution_rate'])
        num_cols = config['num_cols']
        assert dil_rate.shape == (8, num_cols)
        self._dilution_rate = ham_utils.create_plate(dil_rate)

    def dilution_rate(self):
        return self._dilution_rate
    

class ScheduledStringency(LagoonStringency):

    def __init__(self, schedule): 
        self._schedule = schedule
        self._curr_prance_round = None 

    def dilution_rate(self):
        if self._curr_prance_round is None: 
            raise ValueError('ScheduledStringency: Round not set prior to calling dilution_rate')
        return self._schedule(self._curr_prance_round)
    
    def set_round(self, rnd): 
        self._curr_prance_round = rnd
    

class Lagoon:

    def __init__(self, ham: Hamilton, inducer_hhs: HeaterShaker,
                 ap_hhs: HeaterShaker, pp_hhs: HeaterShaker, lagoon_hhs: HeaterShaker, sample_plate: Plate96,
                 temp_plate: Plate96, med_res: list, ara_res: list, waste_res: list, 
                 induction_tips: Tip96, ap_tips: Tip96, pp_tips: Tip96, lagoon_tips: Tip96, 
                 plate_storage: PlateStorage, plate_reader: PlateReader, config: dict, run_dir: Path):
        self._ham = ham
        self._inducer_hhs = inducer_hhs
        self._ap_hhs = ap_hhs
        self._pp_hhs = pp_hhs
        self._lagoon_hhs = lagoon_hhs
        self._sample_plate = sample_plate
        self._temp_plate = temp_plate
        self._med_res = med_res
        self._ara_res = ara_res
        self._waste_res = waste_res
        self._ara_tips = induction_tips[:, 11]
        self._lagoon_medium_tips = induction_tips[:, 10]
        self._induction_tips = induction_tips
        self._ap_tips = ap_tips
        self._pp_tips = pp_tips
        self._lagoon_tips = lagoon_tips
        self._plate_storage = plate_storage
        self._plate_reader = plate_reader
        self._config = config
        self._run_dir = run_dir
        # TODO: set start round
        self._round = 0

    def restore_state(self, curr_round):
        self._round = curr_round

    def check(self):
        # Check plate storage
        self._plate_storage.check()
        # Check that OD measurement works
        self._plate_storage.get_plate(
            pos_to=self._sample_plate, storage_plate=self._plate_storage.curr_plate_pos())
        self._plate_reader.read_lum()
        self._plate_storage.store_plate(
            pos_from=self._sample_plate, storage_pos=self._plate_storage.curr_plate_pos())

    def induce(self, ap_vols: pd.DataFrame, pp_vols: pd.DataFrame, ara_vols: pd.DataFrame):
        logger.info(f'Lagoon induction round {self._round}')

        num_cols = self._config['num_cols']
        assert ap_vols.shape == (8, num_cols)
        ap_vols = ap_vols.iloc[:, :num_cols]
        assert pp_vols.shape == (8, num_cols)

        self._inducer_hhs.pause()
        
        # Add AP strain
        self._ap_hhs.pause(unlock=False)
        ap_lv = pipetting.pipette_plate_to_plate(self._ham, self._ap_hhs.loc(), self._inducer_hhs.loc(),
                                                 self._ap_tips, ap_vols, pipetting.liq_class_1ml_induce,
                                                 liquid_height=pipetting.AIR_DISPENCE_HEIGHT_DWP)
        self._ap_hhs.resume()
        
        # Add PP strain
        if np.any(pp_vols > 0): 
            self._pp_hhs.pause(unlock=False)
            pp_lv = pipetting.pipette_plate_to_plate(self._ham, self._pp_hhs.loc(), self._inducer_hhs.loc(),
                                             self._pp_tips, pp_vols, pipetting.liq_class_1ml_induce,
                                             liquid_height=pipetting.AIR_DISPENCE_HEIGHT_DWP)
            self._pp_hhs.resume()
        else: 
            pp_lv = None
        
        # Add arabinose
        if self._config['ara_conc'] > 0:
            pipetting.add_media(self._ham, ara_vols, self._inducer_hhs.loc(), self._ara_res,
                                self._ara_tips, num_cols,
                                pipetting.liq_class_1ml_induce,
                                dispense_height=pipetting.AIR_DISPENCE_HEIGHT_DWP)
        
        self._inducer_hhs.resume()
        return ap_lv, pp_lv

    def sample_and_dilute(self, dilution_vols, take_sample=False):
        """ Takes a sample from the lagoon, dilutes it and returns the liquid height of the lagoon after the dilution.

        Args:
            dilution_vols: volume to dilute with. 
        """
        logger.info(f'Lagoon dilution round {self._round}')
        self._round_dir = self._run_dir / f'round{self._round:03d}'
        self._round_dir.mkdir(exist_ok=True)

        with open(self._round_dir / 'lagoon_config.json', 'w') as f:
            json.dump(self._config, f)

        self._lagoon_hhs.pause(unlock=False)
        waste_vols = dilution_vols.copy()
        if take_sample:
            self._plate_storage.get_plate(self._sample_plate)
            lagoon_lv = pipetting.pipette_sample(self._ham, self._lagoon_hhs.loc(), self._sample_plate,
                                                 self._lagoon_tips, self._config['sample_volume'], self._config['num_cols'],
                                                 pipetting.liq_class_1ml_sample, use_lld=True)
            logger.info(f'Lagoon liquid height round {self._round}')
            logger.info(lagoon_lv)

            waste_vols = dilution_vols - \
                (self._config['lagoon_well_volume'] - lagoon_lv)
            waste_vols = np.maximum(waste_vols, 0)
            logger.debug(f'Lagoon take-out vol round {self._round}')
            logger.debug(waste_vols)
            self._take_measurements()
            stored_pos = self._plate_storage.store_plate(self._temp_plate)
            logger.info(f'Measured lagoon sample stored at {stored_pos}')
        else:
            # compensate for evaporation + some error.
            # One one hand this skews dilution rate, but on the other it prevents complete removal of medium
            # Especially important for aggressive dilution rates.
            waste_vols -= EVAPORATION_COMPENSATION_VOLUME

        waste_vols = np.maximum(waste_vols, 0)
        self._remove_lagoon_waste(waste_vols)
        self._add_bacteria(dilution_vols.iloc[:, :self._config['num_cols']])
        self._lagoon_hhs.resume()
        self._round += 1

    def _take_measurements(self):
        logger.info('Taking a sample to measure Luminescence')
        self._plate_reader.take_plate(self._sample_plate)

        for meas_name, exp_path in self._config['measurements']:
            res_path = self._round_dir / f'{meas_name}.csv'
            if 'od' in meas_name: #TODO: refactor, this is horrible 
                meas_vals = self._plate_reader.read_od(
                    sample_vol=self._config['sample_volume'], 
                    plate_type=self._config['sample_plate_type'],
                    exp_path=exp_path).iloc[:, :self._config['num_cols']]
            else: 
                meas_vals = self._plate_reader.read_plate(exp_path, res_path).iloc[:, :self._config['num_cols']]
            logger.info(f'Measured {meas_name} round {self._round}')
            logger.info(meas_vals)
            meas_vals.to_csv(res_path)

        self._plate_reader.return_plate(self._temp_plate)

    def _remove_lagoon_waste(self, vol):
        if isinstance(vol, int):
            vol = pd.DataFrame(np.full((8, self._config['num_cols']), vol))
        pipetting.remove_media(self._ham, self._lagoon_hhs.loc(), self._waste_res,
                               self._lagoon_tips, vol, self._config['num_cols'],
                               pipetting.liq_class_1ml_waste)

    def _add_bacteria(self, dilutions_vols):
        self._inducer_hhs.pause(unlock=False)
        pipetting.pipette_plate_to_plate(self._ham, self._inducer_hhs.loc(), self._lagoon_hhs.loc(),
                                         self._induction_tips, dilutions_vols, pipetting.liq_class_1ml_medium,
                                         liquid_height=pipetting.AIR_DISPENCE_HEIGHT_DWP)
        self._inducer_hhs.resume()

  
class LagoonController:

    def __init__(self, lagoon: Lagoon, stringency: LagoonStringency, config: dict):
        self._lagoon = lagoon
        self._config = config
        self._lagoon_vol = self._config['lagoon_well_volume']
        self._stringency = stringency
        self._sample_vol = self._config['sample_volume']
        self._ara_conc = self._config['ara_conc']
        self._pp_fraction = np.array(self._config['pp_concentration'])
        assert np.all(self._pp_fraction >= 0)
        assert np.all(self._pp_fraction <= 1)
        assert self._pp_fraction.shape == (8, self._config['num_cols'])
       
        
        

    def _calc_dil_vols(self, take_sample):
        d_vol = self._stringency.dilution_rate() * self._lagoon_vol
        if take_sample:
            d_vol = np.maximum(d_vol, self._sample_vol)
        ara_vol = d_vol * self._ara_conc
        bact_vol = d_vol - ara_vol
        ap_fraction = 1 - self._pp_fraction
        ap_vol = bact_vol * ap_fraction
        pp_vol = bact_vol * self._pp_fraction
        return d_vol, ap_vol, pp_vol, ara_vol
    
    def induce(self, take_sample):
        _, ap_vol, pp_vol, ara_vol = self._calc_dil_vols(take_sample)
        self._lagoon.induce(ap_vol, pp_vol, ara_vol)

    def sample_and_dilute(self, take_sample):
        d_vol, _, _, _ = self._calc_dil_vols(take_sample)
        self._lagoon.sample_and_dilute(d_vol,
            take_sample=take_sample)
