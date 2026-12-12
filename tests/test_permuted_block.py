import unittest

from clinical_rand_cli.audit import csv_text
from clinical_rand_cli.engines import (
    default_block_sizes,
    generate_permuted_block,
    ratio_text,
)
from clinical_rand_cli.errors import ClinicalRandError

ARMS = [("Control", 1), ("Treatment", 1)]


def blocks(result):
    grouped = {}
    for row in result.rows:
        grouped.setdefault((row["stratum"], row["block"]), []).append(row)
    return grouped


class PermutedBlockGenerationTests(unittest.TestCase):
    def test_fixed_block_counts(self):
        result = generate_permuted_block(ARMS, 40, seed="s1")
        self.assertEqual(result.summary["by_arm"], {"Control": 20, "Treatment": 20})
        self.assertEqual(len(result.rows), 40)

    def test_each_block_has_equal_arms(self):
        result = generate_permuted_block(ARMS, 40, block_sizes=[4], seed="s1")
        for members in blocks(result).values():
            self.assertEqual(len(members), 4)
            self.assertEqual(sum(row["arm"] == "Control" for row in members), 2)

    def test_deterministic_same_seed(self):
        first = generate_permuted_block(ARMS, 80, seed="alpha")
        second = generate_permuted_block(ARMS, 80, seed="alpha")
        self.assertEqual(first.rows, second.rows)

    def test_different_seed_changes_sequence(self):
        first = generate_permuted_block(ARMS, 80, seed="alpha")
        second = generate_permuted_block(ARMS, 80, seed="beta")
        self.assertNotEqual(first.rows, second.rows)

    def test_default_block_size_is_four_for_1_to_1(self):
        self.assertEqual(default_block_sizes(ARMS), [4])
        result = generate_permuted_block(ARMS, 8, seed="s")
        self.assertEqual(result.parameters["block_sizes"], [4])

    def test_default_block_size_is_six_for_1_to_2(self):
        arms = [("Control", 1), ("Treatment", 2)]
        self.assertEqual(default_block_sizes(arms), [6])
        result = generate_permuted_block(arms, 12, seed="s")
        self.assertEqual(result.summary["by_arm"], {"Control": 4, "Treatment": 8})

    def test_ratio_2_to_1_block_six(self):
        arms = [("A", 2), ("B", 1)]
        result = generate_permuted_block(arms, 30, block_sizes=[6], seed="s")
        for members in blocks(result).values():
            self.assertEqual(len(members), 6)
            self.assertEqual(sum(row["arm"] == "A" for row in members), 4)
            self.assertEqual(sum(row["arm"] == "B" for row in members), 2)

    def test_three_arms_default_block(self):
        arms = [("A", 1), ("B", 1), ("C", 1)]
        result = generate_permuted_block(arms, 30, seed="s")
        self.assertEqual(result.parameters["block_sizes"], [6])
        self.assertEqual(result.summary["by_arm"], {"A": 10, "B": 10, "C": 10})

    def test_variable_block_sizes_all_allowed(self):
        result = generate_permuted_block(ARMS, 120, block_sizes=[4, 6], seed="v")
        sizes = [len(members) for members in blocks(result).values()]
        self.assertEqual(sum(sizes), 120)
        self.assertTrue(set(sizes) <= {4, 6})
        self.assertGreaterEqual(len(set(sizes)), 2)

    def test_variable_blocks_avoid_immediate_repetition(self):
        result = generate_permuted_block(ARMS, 120, block_sizes=[4, 6], seed="v")
        sizes = [len(members) for members in blocks(result).values()]
        repeats = sum(1 for left, right in zip(sizes, sizes[1:]) if left == right)
        self.assertLessEqual(repeats, 1)

    def test_variable_blocks_fill_n_10(self):
        result = generate_permuted_block(ARMS, 10, block_sizes=[4, 6], seed="v")
        self.assertEqual(len(result.rows), 10)
        self.assertEqual(sorted(len(members) for members in blocks(result).values()), [4, 6])

    def test_variable_blocks_fill_n_14(self):
        result = generate_permuted_block(ARMS, 14, block_sizes=[4, 6], seed="v")
        self.assertEqual(len(result.rows), 14)

    def test_unsorted_block_sizes_accepted(self):
        result = generate_permuted_block(ARMS, 20, block_sizes=[6, 4], seed="v")
        self.assertEqual(len(result.rows), 20)

    def test_feasible_but_non_divisible(self):
        result = generate_permuted_block(ARMS, 10, block_sizes=[4, 6], seed="v")
        self.assertEqual(sum(result.summary["by_arm"].values()), 10)

    def test_infeasible_small_n(self):
        with self.assertRaises(ClinicalRandError):
            generate_permuted_block(ARMS, 2, block_sizes=[4, 6], seed="v")

    def test_fixed_block_n_not_divisible(self):
        with self.assertRaises(ClinicalRandError):
            generate_permuted_block(ARMS, 10, block_sizes=[4], seed="v")

    def test_block_size_not_multiple_of_ratio(self):
        arms = [("A", 1), ("B", 2)]
        with self.assertRaises(ClinicalRandError):
            generate_permuted_block(arms, 12, block_sizes=[4], seed="v")

    def test_zero_sample_size(self):
        with self.assertRaises(ClinicalRandError):
            generate_permuted_block(ARMS, 0, seed="v")

    def test_negative_sample_size(self):
        with self.assertRaises(ClinicalRandError):
            generate_permuted_block(ARMS, -4, seed="v")

    def test_sequence_is_contiguous(self):
        result = generate_permuted_block(ARMS, 40, seed="s")
        self.assertEqual([row["sequence"] for row in result.rows], list(range(1, 41)))

    def test_envelopes_are_unique(self):
        result = generate_permuted_block(ARMS, 40, seed="s")
        self.assertEqual(len({row["envelope"] for row in result.rows}), 40)

    def test_stratified_per_stratum_counts(self):
        strata = [("site", ["S1", "S2"]), ("sex", ["F", "M"])]
        result = generate_permuted_block(ARMS, 12, strata=strata, seed="s")
        self.assertEqual(len(result.rows), 48)
        self.assertEqual(result.summary["strata_count"], 4)
        for name, info in result.summary["by_stratum"].items():
            self.assertEqual(info["allocations"], 12)
            self.assertEqual(info["by_arm"], {"Control": 6, "Treatment": 6})

    def test_stratified_cartesian_order(self):
        strata = [("site", ["S1", "S2"]), ("sex", ["F", "M"])]
        result = generate_permuted_block(ARMS, 4, strata=strata, seed="s")
        observed = []
        for row in result.rows:
            key = (row["site"], row["sex"])
            if not observed or observed[-1] != key:
                observed.append(key)
        self.assertEqual(observed, [("S1", "F"), ("S1", "M"), ("S2", "F"), ("S2", "M")])

    def test_stratum_key_format(self):
        result = generate_permuted_block(
            ARMS, 4, strata=[("site", ["S1"]), ("sex", ["F"])], seed="s"
        )
        self.assertEqual(result.rows[0]["stratum"], "site=S1|sex=F")

    def test_factor_columns_present(self):
        result = generate_permuted_block(
            ARMS, 4, strata=[("site", ["S1"]), ("sex", ["F"])], seed="s"
        )
        self.assertEqual(
            result.columns,
            [
                "sequence",
                "site",
                "sex",
                "stratum",
                "block",
                "position_in_block",
                "envelope",
                "arm",
            ],
        )

    def test_positions_restart_each_block(self):
        result = generate_permuted_block(ARMS, 16, block_sizes=[4], seed="s")
        for members in blocks(result).values():
            self.assertEqual([row["position_in_block"] for row in members], [1, 2, 3, 4])

    def test_large_schedule_counts(self):
        result = generate_permuted_block(ARMS, 1000, seed="large")
        self.assertEqual(result.summary["by_arm"], {"Control": 500, "Treatment": 500})
        self.assertEqual(result.rows[-1]["sequence"], 1000)

    def test_ratio_text(self):
        self.assertEqual(ratio_text(ARMS), "Control:1,Treatment:1")

    def test_csv_is_deterministic(self):
        first = generate_permuted_block(ARMS, 40, seed="s")
        second = generate_permuted_block(ARMS, 40, seed="s")
        self.assertEqual(
            csv_text(first.columns, first.rows), csv_text(second.columns, second.rows)
        )

    def test_csv_header(self):
        result = generate_permuted_block(ARMS, 8, seed="s")
        header = csv_text(result.columns, result.rows).splitlines()[0]
        self.assertEqual(
            header, "sequence,stratum,block,position_in_block,envelope,arm"
        )

    def test_parameters_round_trip(self):
        strata = [("site", ["S1", "S2"])]
        result = generate_permuted_block(ARMS, 8, block_sizes=[4], strata=strata, seed="s")
        self.assertEqual(result.parameters["n_per_stratum"], 8)
        self.assertEqual(result.parameters["block_sizes"], [4])
        self.assertEqual(result.parameters["strata"], [{"name": "site", "levels": ["S1", "S2"]}])

    def test_no_strata_single_stratum_entry(self):
        result = generate_permuted_block(ARMS, 8, seed="s")
        self.assertIn("(all)", result.summary["by_stratum"])


if __name__ == "__main__":
    unittest.main()
