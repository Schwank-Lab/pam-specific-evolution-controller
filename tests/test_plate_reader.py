import unittest 

import numpy as np 
import pandas as pd

import prance.plate_reader as plate_reader

class PlatReaderTest(unittest.TestCase):
    
    def test_cap_od(self):
        curr_od = np.arange(0, 11, step=1)
        last_od = np.full_like(curr_od, 5)
        capped_od = plate_reader.cap_od(curr_od, last_meas_od=last_od, growth_factor=2, target_od=3, error_margin=1) 
        expected_od = np.array([0, 1, 2, 3, 4, 5, 6, 7, 7, 7, 7])
        np.testing.assert_allclose(capped_od, expected_od), capped_od
    
    def test_from_reader_od(self): 
        od_150_tr = pd.DataFrame({0: np.array([0.6   , 0.291 , 0.164 , 0.1065, 0.075 , 0.06  , 0.05  , 0.0455])})
        od_200_bl = pd.DataFrame({0: np.array([0.785 , 0.383 , 0.2085, 0.132 , 0.0925, 0.07  , 0.058 , 0.0505])})
        od_nanodrop = pd.DataFrame({0: np.array([2.69, 1.25, 0.61, 0.33, 0.17, 0.08, 0.04, 0.02])})
        
        conv_150_tr  = plate_reader.PlateReader._from_reader_od(od_150_tr, 150, plate_reader.PlateType.TRANSPARENT)
        conv_200_bl  = plate_reader.PlateReader._from_reader_od(od_150_tr, 150, plate_reader.PlateType.TRANSPARENT)
    
        np.testing.assert_allclose(conv_150_tr, od_nanodrop, atol=0.1)
        np.testing.assert_allclose(conv_200_bl, od_nanodrop, atol=0.1)

if __name__ == '__main__':
    unittest.main()
