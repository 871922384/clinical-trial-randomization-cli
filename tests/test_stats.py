import math
import unittest

from clinical_rand_cli.errors import ClinicalRandError
from clinical_rand_cli.stats import (
    binomial_exact_two_sided,
    chi2_cdf,
    chi2_gof,
    chi2_independence,
    chi2_sf,
    mean,
    sample_variance,
    smd_binary,
    smd_continuous,
)


class ChiSquareTailTests(unittest.TestCase):
    def test_critical_value_df1(self):
        self.assertAlmostEqual(chi2_sf(3.841458820694124, 1), 0.05, places=14)

    def test_critical_value_df2(self):
        self.assertAlmostEqual(chi2_sf(5.991464547107979, 2), 0.05, places=14)

    def test_df2_closed_form(self):
        for value in (0.5, 1.0, 4.0, 10.0):
            self.assertAlmostEqual(chi2_sf(value, 2), math.exp(-value / 2.0), places=15)

    def test_zero_statistic(self):
        self.assertEqual(chi2_sf(0.0, 3), 1.0)

    def test_infinite_statistic(self):
        self.assertEqual(chi2_sf(math.inf, 3), 0.0)

    def test_cdf_complement(self):
        self.assertAlmostEqual(chi2_cdf(4.2, 3) + chi2_sf(4.2, 3), 1.0, places=15)

    def test_invalid_df(self):
        with self.assertRaises(ClinicalRandError):
            chi2_sf(1.0, 0)

    def test_negative_statistic(self):
        with self.assertRaises(ClinicalRandError):
            chi2_sf(-1.0, 1)

    def test_large_tail(self):
        self.assertLess(chi2_sf(100.0, 2), 1e-21)
        self.assertGreater(chi2_sf(100.0, 2), 0.0)


class GoodnessOfFitTests(unittest.TestCase):
    def test_perfect_balance(self):
        result = chi2_gof([10, 10], [0.5, 0.5])
        self.assertEqual(result["statistic"], 0.0)
        self.assertEqual(result["p_value"], 1.0)
        self.assertEqual(result["df"], 1)

    def test_known_imbalance(self):
        result = chi2_gof([20, 10], [0.5, 0.5])
        self.assertAlmostEqual(result["statistic"], 3.333333333333333, places=14)
        self.assertAlmostEqual(result["p_value"], 0.067889154861828963, places=14)

    def test_three_cell_equal(self):
        result = chi2_gof([52, 61, 67], [1 / 3, 1 / 3, 1 / 3])
        self.assertAlmostEqual(result["statistic"], 1.9, places=14)
        self.assertAlmostEqual(result["p_value"], 0.38674102345450123, places=14)

    def test_three_cell_weighted(self):
        result = chi2_gof([20, 45, 55], [1 / 6, 2 / 6, 3 / 6])
        self.assertAlmostEqual(result["statistic"], 1.0416666666666667, places=14)
        self.assertAlmostEqual(result["p_value"], 0.59402532055363511, places=14)

    def test_expected_counts(self):
        result = chi2_gof([20, 45, 55], [1 / 6, 2 / 6, 3 / 6])
        self.assertEqual(result["expected"], [20.0, 40.0, 60.0])

    def test_zero_probability_rejected(self):
        with self.assertRaises(ClinicalRandError):
            chi2_gof([10, 10], [1.0, 0.0])

    def test_probabilities_must_sum_to_one(self):
        with self.assertRaises(ClinicalRandError):
            chi2_gof([10, 10], [0.4, 0.4])

    def test_negative_count_rejected(self):
        with self.assertRaises(ClinicalRandError):
            chi2_gof([-1, 10], [0.5, 0.5])

    def test_length_mismatch_rejected(self):
        with self.assertRaises(ClinicalRandError):
            chi2_gof([1, 2, 3], [0.5, 0.5])

    def test_single_cell_rejected(self):
        with self.assertRaises(ClinicalRandError):
            chi2_gof([10], [1.0])


class IndependenceTests(unittest.TestCase):
    def test_known_2x2(self):
        result = chi2_independence([[10, 20], [20, 10]])
        self.assertAlmostEqual(result["statistic"], 6.666666666666667, places=14)
        self.assertAlmostEqual(result["p_value"], 0.009823274507519247, places=14)
        self.assertEqual(result["df"], 1)

    def test_df_for_3x3(self):
        result = chi2_independence([[5, 10, 15], [10, 10, 10], [15, 10, 5]])
        self.assertEqual(result["df"], 4)

    def test_zero_rows_dropped(self):
        result = chi2_independence([[0, 0, 0], [10, 20, 30], [30, 20, 10]])
        self.assertEqual(result["rows"], 2)
        self.assertEqual(result["df"], 2)

    def test_returns_none_for_degenerate_table(self):
        self.assertIsNone(chi2_independence([[1, 2], [0, 0]]))

    def test_non_rectangular_rejected(self):
        with self.assertRaises(ClinicalRandError):
            chi2_independence([[1, 2], [3]])

    def test_negative_count_rejected(self):
        with self.assertRaises(ClinicalRandError):
            chi2_independence([[1, -2], [3, 4]])

    def test_cramers_v_range(self):
        result = chi2_independence([[10, 20], [20, 10]])
        self.assertGreaterEqual(result["cramers_v"], 0.0)
        self.assertLessEqual(result["cramers_v"], 1.0)

    def test_minimum_expected(self):
        result = chi2_independence([[10, 20], [20, 10]])
        self.assertAlmostEqual(result["min_expected"], 15.0)


class BinomialTests(unittest.TestCase):
    def test_eight_of_ten(self):
        self.assertAlmostEqual(
            binomial_exact_two_sided(8, 10, 0.5), 0.109375, places=15
        )

    def test_ten_of_ten(self):
        self.assertAlmostEqual(
            binomial_exact_two_sided(10, 10, 0.5), 0.001953125, places=15
        )

    def test_zero_of_ten(self):
        self.assertAlmostEqual(
            binomial_exact_two_sided(0, 10, 0.5), 0.001953125, places=15
        )

    def test_two_of_ten(self):
        self.assertAlmostEqual(
            binomial_exact_two_sided(2, 10, 0.5), 0.109375, places=15
        )

    def test_perfect_balance(self):
        self.assertAlmostEqual(binomial_exact_two_sided(50, 100, 0.5), 1.0, places=12)

    def test_probability_bounds(self):
        with self.assertRaises(ClinicalRandError):
            binomial_exact_two_sided(5, 10, 0.0)
        with self.assertRaises(ClinicalRandError):
            binomial_exact_two_sided(5, 10, 1.0)

    def test_success_bounds(self):
        with self.assertRaises(ClinicalRandError):
            binomial_exact_two_sided(11, 10, 0.5)

    def test_zero_trials(self):
        with self.assertRaises(ClinicalRandError):
            binomial_exact_two_sided(0, 0, 0.5)


class SummaryStatisticTests(unittest.TestCase):
    def test_mean(self):
        self.assertAlmostEqual(mean([1.0, 2.0, 3.0]), 2.0)

    def test_mean_empty(self):
        with self.assertRaises(ClinicalRandError):
            mean([])

    def test_sample_variance(self):
        self.assertAlmostEqual(sample_variance([1.0, 2.0, 3.0, 4.0]), 5.0 / 3.0, places=15)

    def test_variance_requires_two(self):
        with self.assertRaises(ClinicalRandError):
            sample_variance([1.0])

    def test_smd_continuous_known(self):
        self.assertAlmostEqual(smd_continuous(10.0, 4.0, 8.0, 4.0), 1.0)

    def test_smd_continuous_sign(self):
        self.assertLess(smd_continuous(8.0, 4.0, 10.0, 4.0), 0.0)

    def test_smd_continuous_zero_variance_equal_means(self):
        self.assertEqual(smd_continuous(5.0, 0.0, 5.0, 0.0), 0.0)

    def test_smd_continuous_zero_variance_unequal_means(self):
        self.assertTrue(math.isinf(smd_continuous(6.0, 0.0, 5.0, 0.0)))

    def test_smd_binary_known(self):
        expected = 0.34 / math.sqrt((0.67 * 0.33 + 0.33 * 0.67) / 2)
        self.assertAlmostEqual(smd_binary(0.67, 0.33), expected, places=15)

    def test_smd_binary_balanced(self):
        self.assertEqual(smd_binary(0.4, 0.4), 0.0)

    def test_smd_binary_extreme(self):
        self.assertTrue(math.isinf(smd_binary(1.0, 0.0)))

    def test_smd_binary_both_one(self):
        self.assertEqual(smd_binary(1.0, 1.0), 0.0)


if __name__ == "__main__":
    unittest.main()
