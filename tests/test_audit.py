import json
import os
import tempfile
import unittest

from clinical_rand_cli.audit import (
    build_receipt,
    csv_text,
    load_receipt,
    sha256_file,
    sha256_text,
    verify_receipt,
    write_receipt,
    write_text,
)
from clinical_rand_cli.engines import generate_permuted_block, generate_simple
from clinical_rand_cli.errors import ClinicalRandError
from clinical_rand_cli.jsonutil import dumps
from clinical_rand_cli.minimization import run_minimization

ARMS = [("Control", 1), ("Treatment", 1)]


def make_permuted(tmpdir, seed="20261212"):
    result = generate_permuted_block(ARMS, 20, block_sizes=[4], seed=seed)
    text = csv_text(result.columns, result.rows)
    schedule_path = os.path.join(tmpdir, "schedule.csv")
    write_text(schedule_path, text)
    receipt = build_receipt(
        result, seed=seed, artifact_filename=schedule_path, artifact_text=text
    )
    receipt_path = os.path.join(tmpdir, "receipt.json")
    write_receipt(receipt_path, receipt)
    return result, text, schedule_path, receipt_path


class ReceiptBuildTests(unittest.TestCase):
    def test_schema_and_tool(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, _, receipt_path = make_permuted(directory)
            receipt = load_receipt(receipt_path)
        self.assertEqual(receipt["schema"], "clinical-rand-receipt/1")
        self.assertEqual(receipt["tool"]["name"], "clinical-rand")
        self.assertEqual(receipt["tool"]["version"], "1.0.0")

    def test_seed_is_not_stored(self):
        with tempfile.TemporaryDirectory() as directory:
            result = generate_permuted_block(ARMS, 8, seed="supersecretseed")
            text = csv_text(result.columns, result.rows)
            receipt = build_receipt(
                result, seed="supersecretseed", artifact_filename="x.csv", artifact_text=text
            )
            payload = dumps(receipt)
        self.assertNotIn("supersecretseed", payload)
        self.assertIn("seed_commitment_sha256", payload)

    def test_receipt_is_deterministic(self):
        with tempfile.TemporaryDirectory() as directory:
            result, text, path, receipt_path = make_permuted(directory)
            first = load_receipt(receipt_path)
            second = build_receipt(
                result, seed="20261212", artifact_filename=path, artifact_text=text
            )
        self.assertEqual(dumps(first), dumps(second))

    def test_no_wall_clock_timestamp(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, _, receipt_path = make_permuted(directory)
            receipt = load_receipt(receipt_path)
        self.assertNotIn("generated_at", receipt)
        self.assertNotIn("timestamp", receipt)

    def test_artifact_digest(self):
        with tempfile.TemporaryDirectory() as directory:
            _, text, schedule_path, receipt_path = make_permuted(directory)
            receipt = load_receipt(receipt_path)
            self.assertEqual(receipt["artifact"]["sha256"], sha256_text(text))
            self.assertEqual(receipt["artifact"]["sha256"], sha256_file(schedule_path))
            self.assertEqual(receipt["artifact"]["rows"], 20)

    def test_arm_counts_in_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, _, receipt_path = make_permuted(directory)
            receipt = load_receipt(receipt_path)
        self.assertEqual(receipt["allocations"]["by_arm"], {"Control": 10, "Treatment": 10})

    def test_structural_checks_present(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, _, receipt_path = make_permuted(directory)
            receipt = load_receipt(receipt_path)
        names = {item["name"] for item in receipt["checks"]}
        self.assertIn("block_ratio_valid", names)
        self.assertIn("sequence_contiguous", names)
        self.assertIn("envelopes_unique", names)
        self.assertTrue(all(item["ok"] for item in receipt["checks"]))

    def test_strata_recorded(self):
        with tempfile.TemporaryDirectory() as directory:
            result = generate_permuted_block(
                ARMS, 8, strata=[("site", ["S1", "S2"])], seed="s"
            )
            text = csv_text(result.columns, result.rows)
            receipt = build_receipt(
                result, seed="s", artifact_filename="x.csv", artifact_text=text
            )
        self.assertIn("by_stratum", receipt["allocations"])
        self.assertEqual(receipt["allocations"]["total"], 16)

    def test_input_descriptor(self):
        with tempfile.TemporaryDirectory() as directory:
            result = generate_simple(ARMS, 10, seed="s")
            text = csv_text(result.columns, result.rows)
            receipt = build_receipt(
                result,
                seed="s",
                artifact_filename="x.csv",
                artifact_text=text,
                input_descriptor={"sha256": "abc", "filename": "input.csv"},
            )
        self.assertEqual(receipt["input"]["sha256"], "abc")


class ReceiptVerificationTests(unittest.TestCase):
    def test_verifies_without_seed(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, schedule_path, receipt_path = make_permuted(directory)
            report = verify_receipt(schedule_path, receipt_path)
        self.assertTrue(report["ok"])
        self.assertTrue(all(item["ok"] for item in report["checks"]))

    def test_verifies_with_seed(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, schedule_path, receipt_path = make_permuted(directory)
            report = verify_receipt(schedule_path, receipt_path, seed="20261212")
        self.assertTrue(report["ok"])

    def test_wrong_seed_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, schedule_path, receipt_path = make_permuted(directory)
            report = verify_receipt(schedule_path, receipt_path, seed="wrong")
        self.assertFalse(report["ok"])
        failed = [item["name"] for item in report["checks"] if not item["ok"]]
        self.assertEqual(failed, ["seed_recomputation"])

    def test_single_byte_tamper_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            _, text, schedule_path, receipt_path = make_permuted(directory)
            write_text(schedule_path, text.replace("Control", "Placebo", 1))
            report = verify_receipt(schedule_path, receipt_path)
        self.assertFalse(report["ok"])
        failed = {item["name"] for item in report["checks"] if not item["ok"]}
        self.assertIn("sha256_matches", failed)
        self.assertIn("arm_counts_match", failed)

    def test_tampered_block_fails_even_with_updated_hash(self):
        with tempfile.TemporaryDirectory() as directory:
            result, text, schedule_path, receipt_path = make_permuted(directory)
            lines = text.splitlines()
            header = lines[0].split(",")
            arm_index = header.index("arm")
            block_index = header.index("block")
            first = next(
                index
                for index in range(1, len(lines))
                if lines[index].split(",")[arm_index] == "Control"
                and lines[index].split(",")[block_index] == "1"
            )
            second = next(
                index
                for index in range(1, len(lines))
                if lines[index].split(",")[arm_index] == "Treatment"
                and lines[index].split(",")[block_index] == "2"
            )
            fields = lines[first].split(",")
            fields[arm_index] = "Treatment"
            lines[first] = ",".join(fields)
            fields = lines[second].split(",")
            fields[arm_index] = "Control"
            lines[second] = ",".join(fields)
            tampered = "\n".join(lines) + "\n"
            write_text(schedule_path, tampered)
            receipt = load_receipt(receipt_path)
            receipt["artifact"]["sha256"] = sha256_text(tampered)
            receipt["artifact"]["bytes"] = len(tampered.encode("utf-8"))
            write_receipt(receipt_path, receipt)
            report = verify_receipt(schedule_path, receipt_path)
        self.assertFalse(report["ok"])
        failed = {item["name"] for item in report["checks"] if not item["ok"]}
        self.assertIn("block_ratio_valid", failed)

    def test_arm_count_mismatch_in_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, schedule_path, receipt_path = make_permuted(directory)
            receipt = load_receipt(receipt_path)
            receipt["allocations"]["by_arm"]["Control"] = 11
            write_receipt(receipt_path, receipt)
            report = verify_receipt(schedule_path, receipt_path)
        self.assertFalse(report["ok"])

    def test_row_count_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            _, text, schedule_path, receipt_path = make_permuted(directory)
            write_text(schedule_path, "\n".join(text.splitlines()[:-1]) + "\n")
            report = verify_receipt(schedule_path, receipt_path)
        self.assertFalse(report["ok"])

    def test_missing_schedule(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, _, receipt_path = make_permuted(directory)
            with self.assertRaises(ClinicalRandError):
                verify_receipt(os.path.join(directory, "missing.csv"), receipt_path)

    def test_missing_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, schedule_path, _ = make_permuted(directory)
            with self.assertRaises(ClinicalRandError):
                verify_receipt(schedule_path, os.path.join(directory, "missing.json"))

    def test_bad_schema(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, _, receipt_path = make_permuted(directory)
            receipt = load_receipt(receipt_path)
            receipt["schema"] = "other/9"
            write_receipt(receipt_path, receipt)
            with self.assertRaises(ClinicalRandError):
                load_receipt(receipt_path)

    def test_invalid_json(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "receipt.json")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("{not json")
            with self.assertRaises(ClinicalRandError):
                load_receipt(path)

    def test_report_shape(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, schedule_path, receipt_path = make_permuted(directory)
            report = verify_receipt(schedule_path, receipt_path)
        self.assertEqual(report["schema"], "clinical-rand-verification/1")
        self.assertIn("checks", report)
        self.assertIn("schedule", report)
        self.assertIn("receipt", report)

    def test_simple_receipt_round_trip(self):
        with tempfile.TemporaryDirectory() as directory:
            result = generate_simple(ARMS, 30, seed="s")
            text = csv_text(result.columns, result.rows)
            schedule_path = os.path.join(directory, "simple.csv")
            write_text(schedule_path, text)
            receipt = build_receipt(
                result, seed="s", artifact_filename=schedule_path, artifact_text=text
            )
            receipt_path = os.path.join(directory, "simple.json")
            write_receipt(receipt_path, receipt)
            report = verify_receipt(schedule_path, receipt_path, seed="s")
        self.assertTrue(report["ok"])

    def test_minimization_receipt_round_trip(self):
        records = [
            {
                "participant_id": f"SYN-E{index:04d}",
                "site": ("S1", "S2")[index % 2],
                "stage": ("I", "II")[index % 2],
            }
            for index in range(1, 41)
        ]
        with tempfile.TemporaryDirectory() as directory:
            input_path = os.path.join(directory, "participants.csv")
            write_text(
                input_path,
                "participant_id,site,stage\n"
                + "\n".join(f"{row['participant_id']},{row['site']},{row['stage']}" for row in records)
                + "\n",
            )
            result = run_minimization(records, arms=ARMS, factors=["site", "stage"], seed="s")
            text = csv_text(result.columns, result.rows)
            schedule_path = os.path.join(directory, "log.csv")
            write_text(schedule_path, text)
            receipt = build_receipt(
                result,
                seed="s",
                artifact_filename=schedule_path,
                artifact_text=text,
                input_descriptor={
                    "filename": "participants.csv",
                    "sha256": sha256_file(input_path),
                    "bytes": os.path.getsize(input_path),
                },
            )
            receipt_path = os.path.join(directory, "log.json")
            write_receipt(receipt_path, receipt)
            report = verify_receipt(
                schedule_path, receipt_path, seed="s", input_path=input_path
            )
        self.assertTrue(report["ok"])


if __name__ == "__main__":
    unittest.main()
