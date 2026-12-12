import json
import os
import tempfile
import unittest

from clinical_rand_cli.errors import ClinicalRandError
from clinical_rand_cli.parsing import (
    load_records,
    normalize_seed,
    parse_block_sizes,
    parse_columns,
    parse_float,
    parse_ratio,
    parse_strata,
)


class RatioTests(unittest.TestCase):
    def test_basic_ratio(self):
        self.assertEqual(parse_ratio("Control:1,Treatment:2"), [("Control", 1), ("Treatment", 2)])

    def test_bare_names_default_to_one(self):
        self.assertEqual(parse_ratio("A,B"), [("A", 1), ("B", 1)])

    def test_equals_separator(self):
        self.assertEqual(parse_ratio("A=2,B=1"), [("A", 2), ("B", 1)])

    def test_whitespace_is_trimmed(self):
        self.assertEqual(parse_ratio(" A : 1 , B : 1 "), [("A", 1), ("B", 1)])

    def test_duplicate_arm_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_ratio("A:1,A:2")

    def test_bad_weight_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_ratio("A:x,B:1")

    def test_zero_weight_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_ratio("A:0,B:1")

    def test_single_arm_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_ratio("A:1")

    def test_empty_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_ratio("   ")

    def test_empty_chunk_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_ratio("A:1,,B:1")


class StrataTests(unittest.TestCase):
    def test_single_factor(self):
        self.assertEqual(parse_strata("site=A,B"), [("site", ["A", "B"])])

    def test_multiple_factors_preserve_order(self):
        self.assertEqual(
            parse_strata("site=A,B;sex=F,M"),
            [("site", ["A", "B"]), ("sex", ["F", "M"])],
        )

    def test_none_and_blank(self):
        self.assertEqual(parse_strata(None), [])
        self.assertEqual(parse_strata("  "), [])

    def test_duplicate_factor_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_strata("site=A,B;site=C")

    def test_duplicate_level_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_strata("site=A,A")

    def test_missing_equals_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_strata("site")

    def test_empty_level_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_strata("site=A,")


class BlockSizeTests(unittest.TestCase):
    def test_basic(self):
        self.assertEqual(parse_block_sizes("4,6,8"), [4, 6, 8])

    def test_deduplicate_preserving_order(self):
        self.assertEqual(parse_block_sizes("6,4,6"), [6, 4])

    def test_none(self):
        self.assertIsNone(parse_block_sizes(None))

    def test_invalid(self):
        with self.assertRaises(ClinicalRandError):
            parse_block_sizes("4,x")

    def test_negative(self):
        with self.assertRaises(ClinicalRandError):
            parse_block_sizes("-4")

    def test_empty_chunk(self):
        with self.assertRaises(ClinicalRandError):
            parse_block_sizes("4,,6")


class ColumnTests(unittest.TestCase):
    def test_basic(self):
        self.assertEqual(parse_columns("age,bmi,site"), ["age", "bmi", "site"])

    def test_blank(self):
        self.assertEqual(parse_columns(""), [])

    def test_duplicate_rejected(self):
        with self.assertRaises(ClinicalRandError):
            parse_columns("age,age")


class SeedTests(unittest.TestCase):
    def test_int(self):
        self.assertEqual(normalize_seed(42), "42")

    def test_string(self):
        self.assertEqual(normalize_seed("trial-1"), "trial-1")

    def test_empty_string_rejected(self):
        with self.assertRaises(ClinicalRandError):
            normalize_seed("")

    def test_bool_rejected(self):
        with self.assertRaises(ClinicalRandError):
            normalize_seed(True)


class RecordLoadingTests(unittest.TestCase):
    def test_load_csv(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "data.csv")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("id,arm,age\nSYN-1,A,50\nSYN-2,B,60\n")
            rows, columns = load_records(path)
        self.assertEqual(columns, ["id", "arm", "age"])
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["arm"], "A")

    def test_load_json_array(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "data.json")
            with open(path, "w", encoding="utf-8") as handle:
                json.dump([{"id": "SYN-1", "arm": "A"}], handle)
            rows, _ = load_records(path)
        self.assertEqual(rows[0]["id"], "SYN-1")

    def test_load_json_rows_object(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "data.json")
            with open(path, "w", encoding="utf-8") as handle:
                json.dump({"rows": [{"id": "SYN-1"}]}, handle)
            rows, _ = load_records(path)
        self.assertEqual(len(rows), 1)

    def test_missing_required_column(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "data.csv")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("id,arm\nSYN-1,A\n")
            with self.assertRaises(ClinicalRandError):
                load_records(path, required=["stage"])

    def test_missing_file(self):
        with self.assertRaises(ClinicalRandError):
            load_records("/nonexistent/path/data.csv")

    def test_empty_csv(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "data.csv")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("id,arm\n")
            with self.assertRaises(ClinicalRandError):
                load_records(path)

    def test_invalid_json(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "data.json")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("{oops")
            with self.assertRaises(ClinicalRandError):
                load_records(path)

    def test_parse_float_rejects_text(self):
        with self.assertRaises(ClinicalRandError):
            parse_float("abc", field="age")

    def test_parse_float_rejects_nan(self):
        with self.assertRaises(ClinicalRandError):
            parse_float("nan", field="age")

    def test_parse_float_accepts_number(self):
        self.assertEqual(parse_float(" 12.5 ", field="age"), 12.5)


if __name__ == "__main__":
    unittest.main()
