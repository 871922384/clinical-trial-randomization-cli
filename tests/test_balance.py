import json
import math
import unittest

from clinical_rand_cli.balance import balance_check
from clinical_rand_cli.errors import ClinicalRandError
from clinical_rand_cli.jsonutil import dumps


def rows_two_arms():
    return [
        {"id": "SYN-1", "arm": "A", "age": "10", "sex": "M", "stage": "I"},
        {"id": "SYN-2", "arm": "A", "age": "12", "sex": "M", "stage": "I"},
        {"id": "SYN-3", "arm": "A", "age": "14", "sex": "F", "stage": "II"},
        {"id": "SYN-4", "arm": "B", "age": "8", "sex": "F", "stage": "I"},
        {"id": "SYN-5", "arm": "B", "age": "10", "sex": "F", "stage": "II"},
        {"id": "SYN-6", "arm": "B", "age": "12", "sex": "M", "stage": "II"},
    ]


def rows_balanced():
    return [
        {"id": "SYN-1", "arm": "A", "age": "10", "sex": "M", "stage": "I"},
        {"id": "SYN-2", "arm": "A", "age": "12", "sex": "F", "stage": "II"},
        {"id": "SYN-3", "arm": "B", "age": "10", "sex": "M", "stage": "I"},
        {"id": "SYN-4", "arm": "B", "age": "12", "sex": "F", "stage": "II"},
    ]


class ContinuousBalanceTests(unittest.TestCase):
    def test_known_smd(self):
        result = balance_check(rows_two_arms(), continuous=["age"])
        comparisons = result["continuous"][0]["comparisons"]
        self.assertAlmostEqual(comparisons[0]["smd"], 1.0, places=14)
        self.assertAlmostEqual(comparisons[1]["smd"], -1.0, places=14)

    def test_max_abs_smd(self):
        result = balance_check(rows_two_arms(), continuous=["age"])
        self.assertAlmostEqual(result["continuous"][0]["max_abs_smd"], 1.0, places=14)

    def test_arm_means_and_sd(self):
        result = balance_check(rows_two_arms(), continuous=["age"])
        by_arm = result["continuous"][0]["by_arm"]
        self.assertAlmostEqual(by_arm["A"]["mean"], 12.0)
        self.assertAlmostEqual(by_arm["A"]["sd"], 2.0)
        self.assertAlmostEqual(by_arm["B"]["mean"], 10.0)

    def test_n_used_and_missing(self):
        rows = rows_two_arms()
        rows[0]["age"] = ""
        result = balance_check(rows, continuous=["age"])
        self.assertEqual(result["continuous"][0]["n_used"], 5)
        self.assertEqual(result["continuous"][0]["n_missing"], 1)

    def test_zero_variance_grid(self):
        rows = [
            {"arm": "A", "age": "5"},
            {"arm": "A", "age": "5"},
            {"arm": "B", "age": "5"},
            {"arm": "B", "age": "5"},
        ]
        result = balance_check(rows, continuous=["age"])
        self.assertEqual(result["continuous"][0]["comparisons"][0]["smd"], 0.0)

    def test_zero_variance_difference_is_infinite(self):
        rows = [
            {"arm": "A", "age": "6"},
            {"arm": "A", "age": "6"},
            {"arm": "B", "age": "5"},
            {"arm": "B", "age": "5"},
        ]
        result = balance_check(rows, continuous=["age"])
        self.assertTrue(math.isinf(result["continuous"][0]["comparisons"][0]["smd"]))
        payload = json.loads(dumps(result))
        self.assertIsNone(payload["continuous"][0]["comparisons"][0]["smd"])

    def test_small_group_returns_none(self):
        rows = [
            {"arm": "A", "age": "6"},
            {"arm": "B", "age": "5"},
            {"arm": "B", "age": "7"},
        ]
        result = balance_check(rows, continuous=["age"])
        self.assertIsNone(result["continuous"][0]["comparisons"][0]["smd"])

    def test_non_numeric_rejected(self):
        rows = rows_two_arms()
        rows[0]["age"] = "old"
        with self.assertRaises(ClinicalRandError):
            balance_check(rows, continuous=["age"])


class BinaryBalanceTests(unittest.TestCase):
    def test_known_binary_smd(self):
        result = balance_check(rows_two_arms(), categorical=["sex"])
        comparison = [
            item for item in result["categorical"][0]["comparisons"] if item["level"] == "M"
        ][0]
        self.assertAlmostEqual(comparison["smd"], 1 / math.sqrt(2), places=14)

    def test_reference_level_is_sorted_first(self):
        result = balance_check(rows_two_arms(), categorical=["sex"])
        levels = {item["level"] for item in result["categorical"][0]["comparisons"]}
        self.assertEqual(levels, {"F", "M"})

    def test_proportions(self):
        result = balance_check(rows_two_arms(), categorical=["sex"])
        by_arm = result["categorical"][0]["by_arm"]
        self.assertAlmostEqual(by_arm["A"]["proportions"]["M"], 2 / 3)
        self.assertAlmostEqual(by_arm["B"]["proportions"]["M"], 1 / 3)

    def test_chi_square(self):
        result = balance_check(rows_two_arms(), categorical=["stage"])
        chi2 = result["categorical"][0]["chi2"]
        self.assertAlmostEqual(chi2["statistic"], 2 / 3, places=14)
        self.assertEqual(chi2["df"], 1)
        self.assertAlmostEqual(chi2["p_value"], 0.4142161782425251, places=14)

    def test_three_level_table(self):
        rows = [
            {"arm": "A", "stage": "I"},
            {"arm": "A", "stage": "II"},
            {"arm": "A", "stage": "III"},
            {"arm": "B", "stage": "I"},
            {"arm": "B", "stage": "II"},
            {"arm": "B", "stage": "III"},
        ]
        result = balance_check(rows, categorical=["stage"])
        self.assertEqual(result["categorical"][0]["chi2"]["statistic"], 0.0)
        self.assertEqual(result["categorical"][0]["levels"], ["I", "II", "III"])

    def test_extreme_proportion_infinite(self):
        rows = [
            {"arm": "A", "sex": "M"},
            {"arm": "A", "sex": "M"},
            {"arm": "B", "sex": "F"},
            {"arm": "B", "sex": "F"},
        ]
        result = balance_check(rows, categorical=["sex"])
        values = [item["smd"] for item in result["categorical"][0]["comparisons"]]
        self.assertTrue(any(math.isinf(value) for value in values))

    def test_missing_level_value(self):
        rows = rows_two_arms()
        rows[0]["stage"] = ""
        result = balance_check(rows, categorical=["stage"])
        self.assertEqual(result["categorical"][0]["n_missing"], 1)

    def test_empty_categorical_column(self):
        rows = [{"arm": "A", "stage": ""}, {"arm": "B", "stage": ""}]
        with self.assertRaises(ClinicalRandError):
            balance_check(rows, categorical=["stage"])


class SummaryAndComparisonTests(unittest.TestCase):
    def test_max_and_count_over_threshold(self):
        result = balance_check(
            rows_two_arms(), continuous=["age"], categorical=["sex", "stage"]
        )
        summary = result["summary"]
        self.assertAlmostEqual(summary["max_abs_smd"], 1.0, places=14)
        self.assertEqual(summary["n_over_threshold"], 3)
        self.assertTrue(summary["imbalanced"])

    def test_balanced_dataset(self):
        result = balance_check(
            rows_balanced(), continuous=["age"], categorical=["sex", "stage"]
        )
        self.assertEqual(result["summary"]["n_over_threshold"], 0)
        self.assertFalse(result["summary"]["imbalanced"])

    def test_threshold_configurable(self):
        result = balance_check(rows_two_arms(), continuous=["age"], threshold=2.0)
        self.assertEqual(result["summary"]["n_over_threshold"], 0)

    def test_negative_threshold_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check(rows_two_arms(), continuous=["age"], threshold=-0.1)

    def test_three_arms_vs_rest(self):
        rows = []
        for index, arm in enumerate(["A", "B", "C"]):
            for offset in range(2):
                rows.append({"arm": arm, "age": str(10 + index * 3 + offset)})
        result = balance_check(rows, continuous=["age"])
        self.assertEqual(len(result["continuous"][0]["comparisons"]), 3)
        self.assertTrue(
            all(item["comparator"] == "rest" for item in result["continuous"][0]["comparisons"])
        )

    def test_reference_comparison(self):
        rows = []
        for index, arm in enumerate(["A", "B", "C"]):
            for offset in range(2):
                rows.append({"arm": arm, "age": str(10 + index * 3 + offset)})
        result = balance_check(rows, continuous=["age"], reference="A")
        comparisons = result["continuous"][0]["comparisons"]
        self.assertEqual(len(comparisons), 2)
        self.assertTrue(all(item["comparator"] == "A" for item in comparisons))

    def test_missing_reference_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check(rows_two_arms(), continuous=["age"], reference="Z")

    def test_single_arm_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check([{"arm": "A", "age": "1"}], continuous=["age"])

    def test_missing_arm_column_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check([{"group": "A"}], arm_col="arm", continuous=["age"])

    def test_missing_covariate_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check(rows_two_arms(), continuous=["weight"])

    def test_no_covariates_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check(rows_two_arms())

    def test_overlapping_kinds_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check(rows_two_arms(), continuous=["age"], categorical=["age"])

    def test_empty_records_rejected(self):
        with self.assertRaises(ClinicalRandError):
            balance_check([], continuous=["age"])

    def test_schema_and_n(self):
        result = balance_check(rows_two_arms(), continuous=["age"])
        self.assertEqual(result["schema"], "clinical-rand-balance/1")
        self.assertEqual(result["n"], 6)
        self.assertEqual(result["arms"], ["A", "B"])


if __name__ == "__main__":
    unittest.main()
