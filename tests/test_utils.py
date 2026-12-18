import unittest
import tempfile, shutil 
import numpy as np 

from prance.ham_utils import TipRack

class UtilsTest(unittest.TestCase): 
    
    def setUp(self):
        self._tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self._tmp_dir)

    def test_tip_rack(self):
        racks = ['rack1', 'rack2']
        tip_rack = TipRack(racks, start_col=3, start_row=5, state_file=None)
        tips = [tip_rack.next_tip() for _ in range(0, 8*8+3)]
        t_racks, poses = tuple(map(list, zip(*tips)))
        np.testing.assert_equal(t_racks, ['rack1']*len(t_racks))
        expected_poses = list(range(3*8+5, 12*8))
        np.testing.assert_equal(poses, expected_poses)
        rack, tip = tip_rack.next_tip()
        self.assertEqual(rack, 'rack2')
        self.assertEqual(tip, 0)

    def test_rack_state(self): 
        racks = ['rack1', 'rack2']
        state_file = self._tmp_dir + '/test_rack_state.json'
        tip_rack = TipRack(racks, start_row=3, start_col=5, state_file = state_file)

        for _ in range(3):
            tip_rack.next_tips(8)

        rack, tip_pos = tip_rack.next_tip()
        self.assertEqual(rack, 'rack1')
        self.assertEqual(tip_pos, 24)

        tip_rack = TipRack(racks, state_file = state_file)
        rack, tip_pos = tip_rack.next_tip()
        self.assertEqual(rack, 'rack1')
        self.assertEqual(tip_pos, 25)


if __name__ == '__main__':
    unittest.main()         
