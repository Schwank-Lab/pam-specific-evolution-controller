"""The stringency controller run against a simulated lagoon plate, one update per day.

The simulation is deliberately simple: each lagoon's phage grow at a fixed rate per round (in ln
units) that the punishment strain lowers in proportion to its fraction, are diluted by the configured
factor every round, saturate at Ct 10 and fall out of detection above Ct 35.
"""
import json
import unittest
from pathlib import Path

import numpy as np

from controller import plates, update

ROUNDS_PER_DAY = 24
CT_SATURATED = 10
CT_UNDETECTED = 35
D_MIN_LN, D_MAX_LN = 0.5, 2.5  # adjust_pp_fraction_and_dr's limits on ln(dilution factor) per round
SHAPE = (8, 12)


def starting_config(ln_dilution, pp_fraction):
    config = json.loads(Path('run_config/lagoon_config.json').read_text())
    config['lagoon_dilution_rate'] = np.full(SHAPE, update.dilution_factor_to_prance_fraction(np.exp(ln_dilution))).tolist()
    config['pp_concentration'] = np.full(SHAPE, pp_fraction).tolist()
    return config


def run_campaign(growth_rate, pp_penalty, ln_dilution, pp_fraction, ct_start, ct_target, days, ct_noise=0.0):
    """Returns per day the (observed Ct, ln dilution, PP fraction) plates the lagoons ran with."""
    rng = np.random.default_rng(0)
    config = starting_config(ln_dilution, pp_fraction)
    ct_previous = np.full(SHAPE, float(ct_start))
    days_run = []
    for _ in range(days):
        ln_D = np.log(update.prance_fraction_to_dilution_factor(np.array(config['lagoon_dilution_rate'])))
        pp = np.array(config['pp_concentration'])
        net_ln_change = ROUNDS_PER_DAY * (growth_rate - pp_penalty * pp - ln_D)
        ct = np.maximum(ct_previous - net_ln_change / np.log(2), CT_SATURATED)
        ct_observed = ct + rng.normal(0, ct_noise, SHAPE)
        ct_observed = np.where(ct_observed > CT_UNDETECTED, np.nan, ct_observed)
        days_run.append((ct_observed, ln_D, pp))

        dilution, pp_next = update.next_stringency(
            config, plates.create_plate(ct_previous.copy()), plates.create_plate(ct_observed.copy()),
            ROUNDS_PER_DAY, ROUNDS_PER_DAY, ct_target)
        config['lagoon_dilution_rate'] = dilution.tolist()
        config['pp_concentration'] = pp_next.tolist()
        ct_previous = ct_observed
    return days_run


class ClosedLoopTest(unittest.TestCase):

    def assert_within_limits(self, days_run):
        for _, ln_D, pp in days_run:
            # the config stores dilution fractions to 2 decimals, which moves ln(D) by up to ~0.03
            self.assertTrue(np.all(ln_D >= D_MIN_LN - 0.03) and np.all(ln_D <= D_MAX_LN + 0.05))
            self.assertTrue(np.all(pp >= 0) and np.all(pp <= 1))

    def test_reaches_and_holds_target(self):
        days_run = run_campaign(growth_rate=1.0, pp_penalty=0.0, ln_dilution=0.9, pp_fraction=0.0,
                                ct_start=20, ct_target=18, days=8)
        for ct, _, pp in days_run[1:]:
            np.testing.assert_allclose(ct, 18, atol=1.0)
            np.testing.assert_array_equal(pp, 0)
        self.assert_within_limits(days_run)

    def test_holds_target_under_measurement_noise(self):
        days_run = run_campaign(growth_rate=1.0, pp_penalty=0.0, ln_dilution=0.9, pp_fraction=0.0,
                                ct_start=20, ct_target=18, days=8, ct_noise=0.5)
        for ct, _, _ in days_run[2:]:
            self.assertAlmostEqual(ct.mean(), 18, delta=0.5)
            np.testing.assert_allclose(ct, 18, atol=3.0)
        self.assert_within_limits(days_run)

    def test_raises_punishment_while_phage_saturate(self):
        """Phage that outgrow the highest dilution saturate; the PP fraction then rises 0.2 per day,
        and dilution restarts from its minimum after each increase."""
        days_run = run_campaign(growth_rate=3.5, pp_penalty=2.5, ln_dilution=D_MAX_LN, pp_fraction=0.0,
                                ct_start=20, ct_target=18, days=6)
        for day, (ct, ln_D, pp) in enumerate(days_run):
            np.testing.assert_allclose(pp, 0.2 * day)
            np.testing.assert_array_equal(ct, CT_SATURATED)
            if day > 0:
                np.testing.assert_allclose(ln_D, D_MIN_LN, atol=0.03)
        self.assert_within_limits(days_run)

    def test_backs_off_when_phage_wash_out(self):
        """Phage below detection give no growth estimate; the PP fraction then falls 0.2 per day at
        the lowest dilution."""
        days_run = run_campaign(growth_rate=0.2, pp_penalty=0.5, ln_dilution=1.0, pp_fraction=0.6,
                                ct_start=30, ct_target=18, days=5)
        for day, (ct, ln_D, pp) in enumerate(days_run):
            self.assertTrue(np.all(np.isnan(ct)))
            np.testing.assert_allclose(pp, max(0.6 - 0.2 * day, 0), atol=1e-9)
            if day > 0:
                np.testing.assert_allclose(ln_D, D_MIN_LN, atol=0.03)
        self.assert_within_limits(days_run)


if __name__ == '__main__':
    unittest.main()
