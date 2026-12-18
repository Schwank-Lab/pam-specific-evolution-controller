import numpy as np
import pandas as pd
import logging
from pathlib import Path
from datetime import datetime
import shutil

from pyhamilton import HamiltonInterface, Plate96
from pyhamilton import (plate_reader_init, plate_reader_door_open, plate_reader_door_close,
                        plate_reader_read_plate)
from pyhamilton import (move_plate, GRIP_MODE_SMALL_SIDE)

import prance.ham_utils as ham_utils

FOLDER = Path(__file__).parent

logger = logging.getLogger('spcas9ps')


class PlateType:

    UNKNOWN = 0
    TRANSPARENT = 1
    BLACK = 2


od_calibration_map = {
    PlateType.TRANSPARENT:
    {250: (3.0737225061122335, -0.15060995924581289),
     200: (3.782894974203559, -0.16930103817151976),
     150: (4.834198733627628, -0.19240057965120727),
     100: (7.504118304205406, -0.2817606697214704)},
    PlateType.BLACK:
    {250: (3.0422001894247623, -0.15933442531595254),
     200: (3.6466695814961096, -0.16240606503404098),
     150: (4.701125692058084, -0.19040093603236796),
     100: (7.126380551579759, -0.2652083057401041)},
}


def cap_od(curr_od, last_meas_od, growth_factor, target_od, error_margin=0.2):
    if last_meas_od is None:
        logger.info(
            'plate_reader#cap_od: No previous OD measurements. Using the current OD as the first measurement.')
        capped_od = curr_od
    else:
        # TODO: this is wrong, because last measured OD could have been many mesurement rounds ago.
        # assuming that last round OD was equalized to target od
        est_od = np.minimum(last_meas_od, target_od) * \
            growth_factor + error_margin
        capped_od = np.minimum(curr_od, est_od)
    return capped_od

GRIP_WIDTH_CLOSED = 80 # mm
GRIP_WIDTH_OPEN = 87 # mm
GRIP_HEIGHT = 5.0 # mm
GRIP_SIDE = GRIP_MODE_SMALL_SIDE

class PlateReader:

    tmp_res_dir = FOLDER / 'tmp'
    sim_data = FOLDER / 'PlateReaderSimulationData.csv'
    # TODO: create from layout

    def __init__(self, ham: HamiltonInterface, loc: Plate96,
                 simulation=False):
        self._ham = ham
        self._loc = loc
        self._simulation = simulation
        plate_reader_init(self._ham)
        self.tmp_res_dir.mkdir(exist_ok=True)

    def open_door(self):
        plate_reader_door_open(self._ham)

    def close_door(self):
        plate_reader_door_close(self._ham)

    def check(self, plate): 
        self.take_plate(plate) 
        self.return_plate(plate)
        
    def take_plate(self, plate):
        # TODO: refactor, plate reader shouldn't handle plate transport.
        self.open_door()
        move_plate(self._ham, plate, self._loc, getInverseGrip=1, 
                   gripWidth=GRIP_WIDTH_CLOSED, widthBefore=GRIP_WIDTH_OPEN,
                   gripHeight=GRIP_HEIGHT, gripMode=GRIP_SIDE)

    def return_plate(self, pos_to):
        self.open_door()
        move_plate(self._ham, self._loc, pos_to, getInverseGrip=1,
                   gripWidth=GRIP_WIDTH_CLOSED, widthBefore=GRIP_WIDTH_OPEN,
                   gripHeight=GRIP_HEIGHT, gripMode=GRIP_SIDE)
        self.close_door()

    def read_od(self, exp_path,
                autocorrect=True, sample_vol: int = None, plate_type: PlateType = PlateType.UNKNOWN, res_path=None):
        res = self.read_plate(exp_path, res_path)
        if autocorrect:
            res = self._from_reader_od(res, sample_vol, plate_type)
        return res

    def read_plate(self, exp_path, res_path=None):
        if res_path is None:
            res_path = self._get_temp_res_path()
        logger.debug('PlateReader#read_plate: storing results to ' + str(res_path))
        if self._simulation:
            logger.debug('PlateReader#read_plate: using simulation data')
            self._get_sim_plate(res_path)
        else:
            self._biotek_read_plate(res_path, exp_path)
        res = self._import_biotek_results(res_path)
        return res

    def _get_temp_res_path(self):
        current_time = datetime.now()
        formatted_time = current_time.strftime('%y%m%d_%H%M')
        res_path = self.tmp_res_dir / f'plate_read_{formatted_time}.csv'
        return res_path

    def _biotek_read_plate(self, res_path, exp_path):
        plate_reader_read_plate(self._ham, experiment_path=str(exp_path),
                                export_path=str(res_path), timeout=600)

    def _get_sim_plate(self, res_path):
        shutil.copy(self.sim_data, res_path)

    @staticmethod
    def _import_biotek_results(res_path):
        import pandas as pd
        df = pd.read_csv(res_path, sep='\t', index_col=0,
                         header=1).iloc[:, :-1]
        df = ham_utils.set_plate_axes(df)
        return df

    @staticmethod
    def _from_reader_od(reader_od: pd.DataFrame, sample_vol: int, plate_type: PlateType):
        """Converts the OD measured by the reader to the ground-truth OD (calibrated using NanoDrop)"""
        assert plate_type in [PlateType.TRANSPARENT,
                              PlateType.BLACK], f'Unknown plate type {plate_type}'
        assert sample_vol in od_calibration_map[plate_type].keys(), f'Unknown sample volume {sample_vol}'
        slope, intercept = od_calibration_map[plate_type][sample_vol]
        def conversion(val): 
            return np.maximum(slope * val + intercept, 0)
        return reader_od.applymap(conversion)
