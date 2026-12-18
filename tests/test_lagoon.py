import unittest
import numpy as np 
from pathlib import Path

from pyhamilton import Plate96, Tip96

from prance.hamilton import Hamilton, TestHamiltonInterface, convert_v_to_h
from prance.plate_reader import PlateReader, PlateType
from prance.plate_storage import PlateStorage
from prance.lagoon import Lagoon, ConstantStringency, StaticStringency, LagoonController, EVAPORATION_COMPENSATION_VOLUME
import prance.incubator as incubator
import prance.ham_utils as ham_utils

def fake_measure_od(low=0.25-0.1, high=0.25+0.1, seed = 256):
    rng = np.random.default_rng(seed)
    matrix = rng.uniform(low, high, size=(8, 12))
    return matrix

class TestLagoon(unittest.TestCase):

    def setUp(self):
        ham_utils.configure_logging()
        od_config = {
            'growth_factor': 2.25, # bacterial growth per dilution interval
            'target_od': 0.3,
        }

        self.config = {
            'lagoon_well_volume': 1000, # in ul
            'sample_volume': 250, # ul
            'ara_conc': 0.1, # ratio of arabinose to medium
            'num_cols': 8,
            'sample_plate_type': PlateType.TRANSPARENT,
            'measurements': []
        } | od_config

        
        ham_int = TestHamiltonInterface(liquid_level=[convert_v_to_h(self.config['lagoon_well_volume'])]*8)
        self.ham = Hamilton(ham_int)
        sample_plate = Plate96('sample_plate')
        mtp_reader_plate = Plate96('mtp_reader_plate')
        self.ap_plate = Plate96('ap_plate')
        self.pp_plate = Plate96('pp_plate')
        self.lagoon_plate = Plate96('lagoon_plate')
        induction_plate = Plate96('induction_plate')
        temp_plate = Plate96('temp_plate')
        med_poss = Plate96('med_res')[:, 0]
        ara_poss = Plate96('ara_res')[:, 0]
        med_poss = Plate96('med_res')[:, 0]
        waste_poss = Plate96('waste_res')[:, 0]
        ap_tips = Tip96('ap_tips')
        pp_tips = Tip96('pp_tips')
        induction_tips = Tip96('induction_tips')
        lagoon_tips = Tip96('lagoon_tips')

        for plate in [sample_plate, med_poss, waste_poss, self.ap_plate, ara_poss, self.lagoon_plate, induction_plate]:
            self.ham.liquid_tracker_init(plate, 0)
        self.ham.liquid_tracker_init(self.lagoon_plate, self.config['lagoon_well_volume'])

        ap_hhs = incubator.HeaterShaker(ham_int, hhs_pos=2, container=self.ap_plate)
        ap_hhs.start_shaking(rpm=100)
        pp_hhs = incubator.HeaterShaker(ham_int, hhs_pos=1, container=self.ap_plate)
        pp_hhs.start_shaking(rpm=100)
        
        lagoon_hhs = incubator.HeaterShaker(ham_int, hhs_pos=4, container=self.lagoon_plate)
        lagoon_hhs.start_shaking(rpm=100)
        inducer_hhs = incubator.HeaterShaker(ham_int, hhs_pos=3, container=induction_plate)
        inducer_hhs.start_shaking(rpm=100)
        plate_storage = PlateStorage(ham_int, plate_stacks=[3, 4], free_stacks=[5], 
                                        plates_per_stack=8)
        plate_reader = PlateReader(ham_int, mtp_reader_plate, simulation=True)
        
        self._lagoon = Lagoon(self.ham, med_res=med_poss, ap_hhs=ap_hhs, pp_hhs=pp_hhs, inducer_hhs=inducer_hhs, lagoon_hhs=lagoon_hhs, 
                              sample_plate = sample_plate, temp_plate=temp_plate, ara_res=ara_poss, waste_res=waste_poss, 
                              induction_tips=induction_tips, ap_tips=ap_tips, pp_tips=pp_tips, lagoon_tips=lagoon_tips, 
                              plate_storage=plate_storage, plate_reader=plate_reader, 
                             config=self.config, run_dir=Path('tmp'))
        
    
    def test_sample_and_dilute__constant_stringency(self): 
        dil_map = 0.5 * np.ones((8, 8))
        config = self.config | {'lagoon_dilution_rate': dil_map, 'pp_concentration': np.zeros_like(dil_map)} # dilution rate per round
        stringency = ConstantStringency(config)
        controller = LagoonController(self._lagoon, stringency, config)

        controller.sample_and_dilute(take_sample=False)
        controller.sample_and_dilute(take_sample=False) 

        lvs = self.ham.liquid_tracker_get_plate_lv(self.lagoon_plate).iloc[:, :self.config['num_cols']]
        np.testing.assert_allclose(lvs, self.config['lagoon_well_volume'] + 2*EVAPORATION_COMPENSATION_VOLUME, atol=0.01)
        
        controller.sample_and_dilute(take_sample=True) 
        lvs = self.ham.liquid_tracker_get_plate_lv(self.lagoon_plate).iloc[:, :self.config['num_cols']]
        np.testing.assert_allclose(lvs, self.config['lagoon_well_volume'] + 2*EVAPORATION_COMPENSATION_VOLUME, atol=0.01)

    def test_sample_and_dilute__static_stringency(self): 
        dil_map = np.array([[0.2]*8, [0.3]*8, [0.5]*8, [0.6]*8, [0.6]*8, [0.6]*8, [0.7]*8, [0.7]*8]).T
        config = self.config | {'lagoon_dilution_rate': dil_map, 'pp_concentration': np.zeros_like(dil_map)} # dilution rate per round
        stringency = StaticStringency(config)
        controller = LagoonController(self._lagoon, stringency, config)

        controller.sample_and_dilute(take_sample=False)
        controller.sample_and_dilute(take_sample=False)
        
        lvs = self.ham.liquid_tracker_get_plate_lv(self.lagoon_plate).iloc[:, :self.config['num_cols']]
        np.testing.assert_allclose(lvs, np.ones((8, 8))*self.config['lagoon_well_volume'] + 2*EVAPORATION_COMPENSATION_VOLUME, atol=0.01)
        
        controller.sample_and_dilute(take_sample=True) 
        lvs = self.ham.liquid_tracker_get_plate_lv(self.lagoon_plate).iloc[:, :self.config['num_cols']]
        np.testing.assert_allclose(lvs, np.ones((8, 8))*self.config['lagoon_well_volume'] + 2*EVAPORATION_COMPENSATION_VOLUME, atol=0.01)

if __name__ == '__main__':
    unittest.main()
