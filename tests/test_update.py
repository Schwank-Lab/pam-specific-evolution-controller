import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from controller import plates, update

CONFIG = Path('run_config/lagoon_config.json')


def write_ct_plate(path, value):
    plates.create_plate(np.full((8, 12), value)).to_csv(path)


class ConversionTest(unittest.TestCase):

    def test_prance_fraction_round_trips(self):
        fractions = np.array([0.0, 0.39, 0.5, 0.9])
        D = update.prance_fraction_to_dilution_factor(fractions)
        np.testing.assert_allclose(D, [1, 1 / 0.61, 2, 10])
        np.testing.assert_allclose(update.dilution_factor_to_prance_fraction(D), fractions)

    def test_matches_config_writer(self):
        """create_lagoon_config's 0.5 volumes/hour is a factor of e^0.5 per hourly round."""
        config = json.loads(CONFIG.read_text())
        D = update.prance_fraction_to_dilution_factor(np.array(config['lagoon_dilution_rate']))
        np.testing.assert_allclose(np.log(D), 0.5, atol=0.01)


class NextStringencyTest(unittest.TestCase):

    def test_hand_computed_lagoon(self):
        """Ct 20 -> 16 over 10 rounds at D = 2: ln-growth (4 ln2 + 10 ln2) / 10 = 1.4 ln2 per round.
        Getting from Ct 16 back to Ct 18 in 10 more rounds needs log2(D) = 1.4 + 2/10 = 1.6."""
        config = json.loads(CONFIG.read_text())
        config['lagoon_dilution_rate'] = np.full((8, 12), 0.5).tolist()
        fraction, pp = update.next_stringency(
            config, plates.create_plate(np.full((8, 12), 20.0)), plates.create_plate(np.full((8, 12), 16.0)),
            rounds_since_previous=10, rounds_until_next=10, ct_target=18)
        np.testing.assert_allclose(fraction, round(1 - 2 ** -1.6, 2))
        np.testing.assert_array_equal(pp, 0)


class UpdateCliTest(unittest.TestCase):

    def run_cli(self, tmp, out_name):
        write_ct_plate(tmp / 'previous.csv', 20.0)
        write_ct_plate(tmp / 'current.csv', 18.0)
        argv = ['update', '--config', str(CONFIG), '--ct-previous', str(tmp / 'previous.csv'),
                '--ct-current', str(tmp / 'current.csv'), '--rounds-since-previous', '24',
                '--rounds-until-next', '24', '--target-ct', '18', '--out', str(tmp / out_name)]
        with patch.object(sys, 'argv', argv):
            update.main()

    def test_writes_next_config_and_keeps_the_rest(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            self.run_cli(tmp, 'next.json')
            before = json.loads(CONFIG.read_text())
            after = json.loads((tmp / 'next.json').read_text())
        changed = {k for k in before if before[k] != after[k]}
        self.assertLessEqual(changed, {'lagoon_dilution_rate', 'pp_concentration'})
        self.assertEqual(np.array(after['lagoon_dilution_rate']).shape, (8, 12))

    def test_rejects_wrongly_shaped_ct_plate(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'cts.csv'
            plates.create_plate(np.full((8, 9), 20.0)).to_csv(path)
            with self.assertRaises(AssertionError):
                update.read_ct_plate(path, num_cols=12)


if __name__ == '__main__':
    unittest.main()
