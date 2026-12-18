import unittest
from unittest.mock import MagicMock
import numpy as np

from prance.hamilton import Hamilton, TestHamiltonInterface, InsufficientLiquidHandler 

from pyhamilton import Plate96, oemerr, ASPIRATE, HamiltonResponse, HamiltonResponseStatus

class TestHamilton(unittest.TestCase):

    def test_liquid_tracker(self):
        ham_int = TestHamiltonInterface()
        ham = Hamilton(ham_int)

        test_plate = Plate96('test_plate')

        ham.liquid_tracker_init(test_plate, 200)

        ham.aspirate(test_plate[:, 0], [100]*8)
        ham.dispense(test_plate[:, 1], [100]*8)

        self.assertEqual(ham.liquid_tracker_get_lv(test_plate[:, 0]), [100]*8)
        self.assertEqual(ham.liquid_tracker_get_lv(test_plate[:, 1]), [300]*8)

    def test_insufficient_liquid_error(self): 
        test_plate = Plate96('test_plate')
        init_volume = 1000
        ham_int = TestHamiltonInterface()
        times_called = 0
        def mock_aspirate(*args, **kwargs): 
            nonlocal times_called
            times_called += 1
            if times_called == 1:
                raise oemerr.InsufficientLiquidError()
            else: 
                return ham_int._response_dict[ASPIRATE.cmd_name]
        ham_int.wait_on_response = mock_aspirate
        ham = Hamilton(ham_int)
        ham.liquid_tracker_init(test_plate, init_volume)

        handler = InsufficientLiquidHandler()
        ham.register_error_handler(oemerr.InsufficientLiquidError, handler)

        lvs = ham.aspirate(test_plate[:, 0], vols=[100]*8)
        self.assertEqual(times_called, 2)
        np.testing.assert_array_equal(lvs, [init_volume-100]*8)

    

if __name__ == '__main__':
    unittest.main()
