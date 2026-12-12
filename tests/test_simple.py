import unittest

from clinical_rand_cli.audit import csv_text
from clinical_rand_cli.engines import generate_simple, ratio_text
from clinical_rand_cli.errors import ClinicalRandError

ARMS = [("A", 1), ("B", 1)]


class SimpleRandomizationTests(unittest.TestCase):
    def test_counts_sum_to_n(self):
        result = generate_simple(ARMS, 100, seed="s")
        self.assertEqual(sum(result.summary["by_arm"].values()), 100)

    def test_known_snapshot(self):
        result = generate_simple(ARMS, 100, seed="s")
        self.assertEqual(result.summary["by_arm"], {"A": 57, "B": 43})
        self.assertEqual(
            [row["arm"] for row in result.rows[:5]], ["A", "A", "A", "A", "A"]
        )

    def test_deterministic(self):
        first = generate_simple(ARMS, 200, seed="alpha")
        second = generate_simple(ARMS, 200, seed="alpha")
        self.assertEqual(first.rows, second.rows)

    def test_different_seed(self):
        first = generate_simple(ARMS, 200, seed="alpha")
        second = generate_simple(ARMS, 200, seed="beta")
        self.assertNotEqual(first.rows, second.rows)

    def test_int_and_string_seed_agree(self):
        first = generate_simple(ARMS, 50, seed=42)
        second = generate_simple(ARMS, 50, seed="42")
        self.assertEqual(first.rows, second.rows)

    def test_three_arms(self):
        arms = [("A", 1), ("B", 1), ("C", 1)]
        result = generate_simple(arms, 300, seed="s")
        self.assertEqual(set(result.summary["by_arm"]), {"A", "B", "C"})
        self.assertEqual(sum(result.summary["by_arm"].values()), 300)

    def test_unequal_ratio_proportions(self):
        arms = [("A", 1), ("B", 3)]
        result = generate_simple(arms, 4000, seed="ratio")
        self.assertEqual(result.summary["by_arm"], {"A": 1008, "B": 2992})
        self.assertAlmostEqual(result.summary["expected_proportions"]["B"], 0.75)

    def test_expected_counts(self):
        arms = [("A", 1), ("B", 3)]
        result = generate_simple(arms, 400, seed="s")
        self.assertAlmostEqual(result.summary["expected_counts"]["A"], 100.0)
        self.assertAlmostEqual(result.summary["expected_counts"]["B"], 300.0)

    def test_sequence_contiguous(self):
        result = generate_simple(ARMS, 30, seed="s")
        self.assertEqual([row["sequence"] for row in result.rows], list(range(1, 31)))

    def test_envelope_matches_sequence(self):
        result = generate_simple(ARMS, 30, seed="s")
        for row in result.rows:
            self.assertEqual(row["envelope"], row["sequence"])

    def test_columns(self):
        result = generate_simple(ARMS, 10, seed="s")
        self.assertEqual(result.columns, ["sequence", "envelope", "arm"])

    def test_csv_header(self):
        result = generate_simple(ARMS, 10, seed="s")
        self.assertEqual(csv_text(result.columns, result.rows).splitlines()[0], "sequence,envelope,arm")

    def test_csv_deterministic(self):
        first = generate_simple(ARMS, 10, seed="s")
        second = generate_simple(ARMS, 10, seed="s")
        self.assertEqual(
            csv_text(first.columns, first.rows), csv_text(second.columns, second.rows)
        )

    def test_zero_n_rejected(self):
        with self.assertRaises(ClinicalRandError):
            generate_simple(ARMS, 0, seed="s")

    def test_negative_n_rejected(self):
        with self.assertRaises(ClinicalRandError):
            generate_simple(ARMS, -10, seed="s")

    def test_parameters(self):
        result = generate_simple(ARMS, 10, seed="s")
        self.assertEqual(result.parameters["n"], 10)
        self.assertEqual(result.parameters["ratio"], "A:1,B:1")

    def test_ratio_text(self):
        self.assertEqual(ratio_text(ARMS), "A:1,B:1")

    def test_all_arms_eventually_used(self):
        result = generate_simple(ARMS, 100, seed="s")
        self.assertTrue(all(count > 0 for count in result.summary["by_arm"].values()))


if __name__ == "__main__":
    unittest.main()
