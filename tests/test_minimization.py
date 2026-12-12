import unittest

from clinical_rand_cli.audit import csv_text
from clinical_rand_cli.errors import ClinicalRandError
from clinical_rand_cli.minimization import (
    candidate_score,
    imbalance_numerator,
    imbalance_score,
    run_minimization,
)

ARMS = [("A", 1), ("B", 1)]


def records(count=120):
    rows = []
    for index in range(1, count + 1):
        rows.append(
            {
                "participant_id": f"SYN-E{index:04d}",
                "site": ("S1", "S2", "S3")[(index - 1) % 3],
                "sex": "M" if index % 2 else "F",
                "age_grp": "under65" if index % 3 else "65plus",
                "stage": ("I", "II", "III")[index % 3],
            }
        )
    return rows


class ImbalanceMetricTests(unittest.TestCase):
    def test_range_observed(self):
        self.assertEqual(imbalance_score({"A": 5, "B": 2, "C": 3}, "range"), 3.0)

    def test_range_candidate(self):
        self.assertEqual(candidate_score({"A": 5, "B": 2, "C": 3}, "A", "range"), 4.0)
        self.assertEqual(candidate_score({"A": 5, "B": 2, "C": 3}, "B", "range"), 2.0)

    def test_variance_observed(self):
        self.assertAlmostEqual(
            imbalance_score({"A": 5, "B": 2, "C": 3}, "variance"), 14.0 / 3.0
        )

    def test_variance_candidate(self):
        self.assertAlmostEqual(
            candidate_score({"A": 5, "B": 2, "C": 3}, "A", "variance"),
            78.0 / 9.0,
        )

    def test_integer_numerator_preserves_order(self):
        counts = {"A": 1, "B": 4, "C": 4}
        self.assertEqual(imbalance_numerator(counts, "range"), 3)
        self.assertEqual(imbalance_numerator(counts, "variance"), 54)

    def test_unknown_metric(self):
        with self.assertRaises(ClinicalRandError):
            imbalance_score({"A": 1, "B": 2}, "median")

    def test_unknown_arm(self):
        with self.assertRaises(ClinicalRandError):
            candidate_score({"A": 1, "B": 2}, "C", "range")

    def test_negative_counts_rejected(self):
        with self.assertRaises(ClinicalRandError):
            imbalance_score({"A": -1, "B": 2}, "range")

    def test_empty_counts_rejected(self):
        with self.assertRaises(ClinicalRandError):
            imbalance_score({}, "range")


class MinimizationRunTests(unittest.TestCase):
    def test_allocates_every_participant(self):
        result = run_minimization(records(), arms=ARMS, factors=["site", "sex", "stage"], seed="s")
        self.assertEqual(len(result.rows), 120)
        self.assertEqual(sum(result.summary["by_arm"].values()), 120)

    def test_deterministic(self):
        first = run_minimization(records(), arms=ARMS, factors=["site", "stage"], seed="s")
        second = run_minimization(records(), arms=ARMS, factors=["site", "stage"], seed="s")
        self.assertEqual(first.rows, second.rows)

    def test_different_seed(self):
        first = run_minimization(records(), arms=ARMS, factors=["site", "stage"], seed="a")
        second = run_minimization(records(), arms=ARMS, factors=["site", "stage"], seed="b")
        self.assertNotEqual([row["arm"] for row in first.rows], [row["arm"] for row in second.rows])

    def test_seed_20261212_is_nearly_balanced(self):
        result = run_minimization(
            records(), arms=ARMS, factors=["age_grp", "stage", "site"], seed=20261212
        )
        counts = result.summary["by_arm"]
        self.assertEqual(sum(counts.values()), 120)
        self.assertLessEqual(abs(counts["A"] - counts["B"]), 4)

    def test_p_bias_one_is_deterministic_best(self):
        rows = records(100)
        for row in rows:
            row["sex"] = "M"
        result = run_minimization(rows, arms=ARMS, factors=["sex"], seed="s", p_bias=1.0)
        self.assertEqual(result.summary["by_arm"], {"A": 50, "B": 50})
        self.assertTrue(all(row["selection"] == "best" for row in result.rows))

    def test_p_bias_half_allowed(self):
        result = run_minimization(records(40), arms=ARMS, factors=["site"], seed="s", p_bias=0.5)
        self.assertEqual(len(result.rows), 40)

    def test_p_bias_below_range_rejected(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(records(10), arms=ARMS, factors=["site"], seed="s", p_bias=0.49)

    def test_p_bias_above_range_rejected(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(records(10), arms=ARMS, factors=["site"], seed="s", p_bias=1.01)

    def test_bad_metric_rejected(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(records(10), arms=ARMS, factors=["site"], seed="s", metric="sd")

    def test_unequal_weights_rejected(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(records(10), arms=[("A", 1), ("B", 2)], factors=["site"], seed="s")

    def test_no_records(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization([], arms=ARMS, factors=["site"], seed="s")

    def test_no_factors(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(records(10), arms=ARMS, factors=[], seed="s")

    def test_duplicate_factors(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(records(10), arms=ARMS, factors=["site", "site"], seed="s")

    def test_missing_factor_column(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(records(10), arms=ARMS, factors=["region"], seed="s")

    def test_missing_id_column(self):
        with self.assertRaises(ClinicalRandError):
            run_minimization(
                records(10), arms=ARMS, factors=["site"], seed="s", id_col="subject"
            )

    def test_empty_factor_value(self):
        rows = records(5)
        rows[2]["site"] = ""
        with self.assertRaises(ClinicalRandError):
            run_minimization(rows, arms=ARMS, factors=["site"], seed="s")

    def test_three_arms(self):
        arms = [("A", 1), ("B", 1), ("C", 1)]
        result = run_minimization(records(90), arms=arms, factors=["site", "stage"], seed="s")
        self.assertEqual(set(result.summary["by_arm"]), {"A", "B", "C"})
        self.assertEqual(sum(result.summary["by_arm"].values()), 90)

    def test_variance_metric(self):
        result = run_minimization(
            records(60), arms=ARMS, factors=["site", "stage"], seed="s", metric="variance"
        )
        self.assertEqual(len(result.rows), 60)
        self.assertEqual(result.summary["metric"], "variance")

    def test_tie_count_at_first_participant(self):
        result = run_minimization(records(5), arms=ARMS, factors=["site"], seed="s")
        self.assertEqual(result.rows[0]["tie_count"], 2)

    def test_chosen_score_not_below_best(self):
        result = run_minimization(records(60), arms=ARMS, factors=["site", "stage"], seed="s")
        for row in result.rows:
            self.assertGreaterEqual(row["score_chosen"], row["score_best"])

    def test_selection_labels(self):
        result = run_minimization(records(60), arms=ARMS, factors=["site"], seed="s", p_bias=0.75)
        self.assertTrue(all(row["selection"] in {"best", "biased-coin"} for row in result.rows))

    def test_coin_labels(self):
        result = run_minimization(records(60), arms=ARMS, factors=["site"], seed="s", p_bias=0.75)
        self.assertTrue(all(row["coin"] in {"best", "random"} for row in result.rows))

    def test_balance_counts_sum_to_arm_counts(self):
        result = run_minimization(
            records(90), arms=ARMS, factors=["site", "sex", "stage"], seed="s"
        )
        for factor, levels in result.balance.items():
            for level, info in levels.items():
                self.assertEqual(sum(info["counts"].values()), info["total"])
                for arm in ("A", "B"):
                    self.assertLessEqual(info["counts"][arm], result.summary["by_arm"][arm])

    def test_balance_contains_all_levels(self):
        result = run_minimization(records(90), arms=ARMS, factors=["site"], seed="s")
        self.assertEqual(set(result.balance["site"]), {"S1", "S2", "S3"})

    def test_columns(self):
        result = run_minimization(records(10), arms=ARMS, factors=["site"], seed="s")
        self.assertEqual(
            result.columns,
            [
                "sequence",
                "participant_id",
                "site",
                "arm",
                "metric",
                "score_best",
                "score_chosen",
                "tie_count",
                "selection",
                "coin",
            ],
        )

    def test_participant_order_preserved(self):
        rows = records(10)
        result = run_minimization(rows, arms=ARMS, factors=["site"], seed="s")
        self.assertEqual(
            [row["participant_id"] for row in result.rows],
            [row["participant_id"] for row in rows],
        )

    def test_csv_deterministic(self):
        first = run_minimization(records(30), arms=ARMS, factors=["site"], seed="s")
        second = run_minimization(records(30), arms=ARMS, factors=["site"], seed="s")
        self.assertEqual(
            csv_text(first.columns, first.rows), csv_text(second.columns, second.rows)
        )

    def test_csv_float_format(self):
        result = run_minimization(
            records(10), arms=ARMS, factors=["site"], seed="s", metric="variance"
        )
        text = csv_text(result.columns, result.rows)
        self.assertIn("score_best", text.splitlines()[0])
        for line in text.splitlines()[1:]:
            self.assertNotIn("e+", line.lower())

    def test_parameters(self):
        result = run_minimization(
            records(10), arms=ARMS, factors=["site"], seed="s", metric="variance", p_bias=0.8
        )
        self.assertEqual(result.parameters["metric"], "variance")
        self.assertEqual(result.parameters["p_bias"], 0.8)
        self.assertEqual(result.parameters["n"], 10)


if __name__ == "__main__":
    unittest.main()
