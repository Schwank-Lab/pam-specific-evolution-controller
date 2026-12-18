import unittest
import numpy as np 
import pandas as pd 
from pathlib import Path

from pyhamilton import Plate96, Tip96

from prance.hamilton import Hamilton, TestHamiltonInterface
import prance.plate_reader as plate_reader
from prance.plate_reader import PlateReader
from prance.plate_storage import PlateStorage
import prance.incubator as incubator
import prance.ham_utils as ham_utils

def fake_measure_od(low=0.25-0.1, high=0.25+0.1, seed = 256):
    rng = np.random.default_rng(seed)
    matrix = rng.uniform(low, high, size=(8, 12))
    return matrix

class TestIncubator(unittest.TestCase):

    def setUp(self):
        ham_utils.configure_logging()
        self.config = {
            'incubator_well_volume': 1200, # in ul
            'sample_volume': 250, # ul
            'sample_plate_type': plate_reader.PlateType.TRANSPARENT,
            'measure_every': 1, # rounds
            'lum_measure_every': 2, # rounds
            'measure_ap_od': True,
            'target_od': 0.3,
            'dilution_interval_mins': 60,
            'growth_factor': 2.25, # bacterial growth per dilution interval
            'hhs_temp': 45, # C
            'hhs_rpm': 750, 
            'induction_time_mins': 20,
            'num_cols': 9,
            'max_dilution_factor': 0.8,
            'induction_vol_ap': 450,
            'od_reader_config': str(Path('run_config/TestPlateReaderExpOD600.xpt').resolve())

        }

        
        ham_int = TestHamiltonInterface()
        self.ham = Hamilton(ham_int)
        sample_plate = Plate96('sample_plate')
        mtp_reader_plate = Plate96('mtp_reader_plate')
        self.ap_plate = Plate96('ap_plate')
        temp_plate = Plate96('temp_plate')
        med_poss = Plate96('med_res')[:, 0]
        waste_poss = Plate96('waste_res')[:, 0]
        ap_sample_tips = Tip96('ap_sample_tips')
        medium_tips = Tip96('medium_tips')[:, 0]

        for plate in [sample_plate, med_poss, waste_poss]:
            self.ham.liquid_tracker_init(plate, 0)
        self.ham.liquid_tracker_init(self.ap_plate, self.config['incubator_well_volume'])

        ap_hhs = incubator.HeaterShaker(ham_int, hhs_pos=4, container=self.ap_plate)
        ap_hhs.start_shaking(self.config['hhs_rpm'])
        plate_storage = PlateStorage(ham_int, plate_stacks=[3, 4], free_stacks=[5], 
                                        plates_per_stack=8)
        od_reader = PlateReader(ham_int, mtp_reader_plate, simulation=True)            
        ap_pipetter = incubator.IncubatorPipettor(self.ham, ap_hhs, med_poss, waste_poss, ap_sample_tips, 
                                                  medium_tips, self.config)
        
        grwoth_rate_controller = incubator.GrowthRateController(init_growth_rate=self.config['growth_factor'])
        self.controller = incubator.IncubatorController(self.ham, ap_pipetter, grwoth_rate_controller, plate_storage, od_reader,
                                            sample_plate=sample_plate, temp_plate=temp_plate, run_dir=Path('tmp'), config=self.config) 
    
    def test_calculate_dilutions(self):
        well_volume = 500
        ods = fake_measure_od()
        target = 0.1
        dilutions, dil_volumes = incubator.calculate_dilution(ods, target, 
                max_dilution_factor=1.0, dest_well_volume=well_volume, src_well_volume=500)
        new_ods = dilutions * ods
        np.testing.assert_allclose(new_ods, target, atol=0.01)
        np.testing.assert_allclose(dil_volumes, dilutions*well_volume, atol=0.01)

    def test_maintain_volume(self): 
    
        self.controller.maintain_od(measure_od=True) 

        lvs = self.ham.liquid_tracker_get_plate_lv(self.ap_plate).iloc[:, :self.config['num_cols']]
        np.testing.assert_allclose(lvs, self.config['incubator_well_volume'], atol=0.01)
        
        self.controller.maintain_od(measure_od=False)

        lvs = self.ham.liquid_tracker_get_plate_lv(self.ap_plate).iloc[:, :self.config['num_cols']]
        np.testing.assert_allclose(lvs, self.config['incubator_well_volume'], atol=0.01)

    

class TestGrowthRateController(unittest.TestCase): 

    def test_calculate_growth_rate(self): 
        ctl = incubator.GrowthRateController(init_growth_rate=2)
        assert ctl.current_growth_rate() == 2, f'{ctl.current_growth_rate()}'

        
        ctl.record_od_and_update_growth_rate(round=0, od=pd.DataFrame([[0.5]]))
        assert ctl.current_growth_rate() == 2, f'{ctl.current_growth_rate()}'
        
        
        ctl.record_dilution(1, 0.5)
        assert ctl.current_growth_rate() == 2, f'{ctl.current_growth_rate()}'

        ctl.record_od_and_update_growth_rate(round=1, od=pd.DataFrame([[1.0]]))
        assert ctl.current_growth_rate() == 4, f'{ctl.current_growth_rate()}'

        ctl.record_dilution(2, 0.5)
        assert ctl.current_growth_rate() == 4, f'{ctl.current_growth_rate()}'

if __name__ == '__main__':
    unittest.main()
