from pathlib import Path
import unittest
from unittest.mock import MagicMock

from prance.hamilton import TestHamiltonInterface
from prance.ham_utils import configure_logging

from prance.lagoon import StaticStringency
from protocols import protocol_prance


class PranceTest(unittest.TestCase):

    def test_prance(self):
        run_dir = configure_logging(testing=True)
        ham_int = TestHamiltonInterface()
        pager = MagicMock()
        ispy_class = MagicMock()

        lagoon_config = protocol_prance.load_lagoon_config(Path('run_config/lagoon_config.json'))

        res = protocol_prance.run_protocol(
            ham_int, pager, ispy_class, simulate=True, num_prance_rounds=2, run_dir=run_dir, 
            lagoon_config=lagoon_config, stringency=StaticStringency(lagoon_config), init_growth_time=0, 
            bact_pregrow=True, run_bact_checks=True, run_lagoon_checks=True, use_pp=True)

        self.assertIsNone(res)

if __name__ == '__main__':
    unittest.main()