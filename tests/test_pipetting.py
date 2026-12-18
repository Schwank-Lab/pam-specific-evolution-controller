import unittest
import pandas as pd 

from pyhamilton import Plate96, Tip96

from prance.hamilton import Hamilton, TestHamiltonInterface
import prance.ham_utils as ham_utils 

import prance.pipetting as pipetting 

class TestPipetting(unittest.TestCase):

    def test_pipette_sample(self):
        ham_int = TestHamiltonInterface()
        ham = Hamilton(ham_int)

        tips = Tip96('tips')
        src_plate = Plate96('src_plate')
        dest_plate = Plate96('dest_plate')

        ham.liquid_tracker_init(src_plate, 200)
        ham.liquid_tracker_init(dest_plate, 0)

        pipetting.pipette_sample(ham, src_plate, dest_plate, tips, vol=150, num_cols=6, liq_class=pipetting.liq_class_1ml)
        
        self.assertEqual(ham.liquid_tracker_get_lv(src_plate[:, :6]), [50]*8*6)
        self.assertEqual(ham.liquid_tracker_get_lv(src_plate[:, 6:]), [200]*8*6)

        self.assertEqual(ham.liquid_tracker_get_lv(dest_plate[:, :6]), [150]*8*6)
        self.assertEqual(ham.liquid_tracker_get_lv(dest_plate[:, 6:]), [0]*8*6)
    
    def test_check_measured_lv(self):
        ham_int = TestHamiltonInterface()
        ham = Hamilton(ham_int)
        expected_lv = 200

        plate = Plate96('plate')
        ham.liquid_tracker_init(plate, expected_lv)

        measured_lv = ham_utils.create_constant_plate(expected_lv, 2)
        self.assertTrue(pipetting.check_measured_lv(ham, measured_lv, plate))

        measured_lv.iloc[0, 0] = expected_lv - 200
        self.assertFalse(pipetting.check_measured_lv(ham, measured_lv, plate))


    
        

if __name__ == '__main__':
    unittest.main()
