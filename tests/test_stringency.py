
import unittest 
import numpy as np 
import pandas as pd

from controller import stringency 

class TestBiologicalCalculations(unittest.TestCase):

    def test_calculate_total_dilution(self):
        D = np.array([[2, 2], [2, 2]])
        K = 3
        total_dilution = stringency.calculate_total_dilution(D, K)
        expected = np.log(2) * 3
        self.assertTrue(np.allclose(total_dilution, expected))

    def test_estimate_phage_propagation(self):
        ct_init = 10
        ct_final = pd.DataFrame([[35, 10], [8, 6]], index=['row1', 'row2'], columns=['col1', 'col2'])
        total_dilution = np.array([[np.log(2), np.log(2)], [np.log(2), np.log(2)]])
        num_rounds = 2
        g_r = stringency.estimate_phage_propagation(ct_init, ct_final, total_dilution, num_rounds, low_th=30)
        # Check that growth rate is calculated correctly for valid Ct values
        self.assertTrue(np.isnan(g_r.iloc[0, 0]))  # ct_final > low_th, so should be NaN
        self.assertFalse(np.isnan(g_r.iloc[0, 1]))  # ct_final < low_th, so should have a value
        self.assertFalse(np.isnan(g_r.iloc[1, 0]))  # ct_final < low_th, so should have a value
        self.assertFalse(np.isnan(g_r.iloc[1, 1]))  # ct_final < low_th, so should have a value

    def test_calculate_dilution_rate(self):
        gr = np.array([[np.log(2), np.log(4)], [np.log(8), np.log(16)]])
        ct_init = np.array([[10, 10], [10, 10]])
        ct_target = np.array([[8, 6], [4, 2]])
        K = 2
        D = stringency.calculate_dilution_rate(gr, ct_init, ct_target, K)
        # Check that dilution rate is calculated and has reasonable values
        self.assertTrue(np.all(D > 0))  # Dilution rates should be positive
        self.assertEqual(D.shape, gr.shape)

    def test_predict_ct(self):
        ct_init = np.array([[10, 10], [10, 10]])
        gr = np.array([[np.log(2), np.log(4)], [np.log(8), np.log(16)]])
        D = np.array([[2, 2], [2, 2]])
        K = 2
        ct_pred = stringency.predict_ct(ct_init, gr, D, K)
        # Check that predicted Ct values are calculated
        self.assertEqual(ct_pred.shape, ct_init.shape)
        # Check that predicted values are reasonable (not NaN or infinite)
        self.assertTrue(np.all(np.isfinite(ct_pred)))


if __name__ == '__main__':
    unittest.main()

class AdjustPpFractionAndDilutionTest(unittest.TestCase):
    """The switching rules of Supplementary Text 2; limits are ln(D) in [0.5, 2.5], PP steps of 0.2."""

    def adjust(self, ln_D_target, pp_prev, ct_final=20.0):
        D, pp = stringency.adjust_pp_fraction_and_dr(
            np.exp(np.array([ln_D_target])), np.array([pp_prev]), np.array([ct_final]))
        return np.log(D)[0], pp[0]

    def test_in_range_keeps_pp_and_uses_target(self):
        self.assertEqual(self.adjust(1.2, 0.4), (1.2, 0.4))

    def test_too_much_dilution_needed_raises_pp_and_restarts_dilution(self):
        ln_D, pp = self.adjust(3.0, 0.4)
        self.assertAlmostEqual(ln_D, 0.5)
        self.assertAlmostEqual(pp, 0.6)

    def test_saturated_titer_raises_pp(self):
        ln_D, pp = self.adjust(1.2, 0.4, ct_final=12.0)
        self.assertAlmostEqual(pp, 0.6)

    def test_at_full_pp_maxes_dilution(self):
        ln_D, pp = self.adjust(3.0, 1.0)
        self.assertAlmostEqual(ln_D, 2.5)
        self.assertEqual(pp, 1.0)

    def test_too_little_dilution_needed_lowers_pp(self):
        ln_D, pp = self.adjust(0.2, 0.4)
        self.assertAlmostEqual(ln_D, 0.5)
        self.assertAlmostEqual(pp, 0.2)

    def test_no_growth_estimate_lowers_pp(self):
        ln_D, pp = self.adjust(np.nan, 0.0)
        self.assertAlmostEqual(ln_D, 0.5)
        self.assertEqual(pp, 0.0)


class SupplementaryFormulaTest(unittest.TestCase):

    def test_growth_rate_matches_supplementary_text_2(self):
        """gr = [ln(N_{i+1} / N_i) + K ln D] / K, with N from Ct as N ~ 2^-Ct."""
        ct_init, ct_final, D, K = 22.0, 19.0, 1.8, 6
        expected = (np.log(2 ** -ct_final / 2 ** -ct_init) + K * np.log(D)) / K
        gr = stringency.estimate_phage_propagation(
            ct_init, pd.DataFrame([[ct_final]]), stringency.calculate_total_dilution(D, K), K)
        self.assertAlmostEqual(gr.iloc[0, 0], expected)
        self.assertAlmostEqual(stringency.predict_ct(ct_init, gr.iloc[0, 0], D, K), ct_final)
