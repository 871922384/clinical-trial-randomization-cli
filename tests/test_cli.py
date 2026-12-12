import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASELINE = os.path.join(ROOT, "examples", "synthetic_baseline.csv")
ENROLLMENT = os.path.join(ROOT, "examples", "synthetic_enrollment.csv")


def run(*args):
    return subprocess.run(
        [sys.executable, "-m", "clinical_rand_cli", *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


class BasicCommandTests(unittest.TestCase):
    def test_version(self):
        result = run("--version")
        self.assertEqual(result.returncode, 0)
        self.assertIn("clinical-rand 1.0.0", result.stdout)

    def test_help(self):
        result = run("--help")
        self.assertEqual(result.returncode, 0)
        self.assertIn("permuted-block", result.stdout)

    def test_engines_text(self):
        result = run("engines")
        self.assertEqual(result.returncode, 0)
        self.assertIn("minimization", result.stdout)

    def test_engines_json(self):
        result = run("engines", "--json")
        payload = json.loads(result.stdout)
        self.assertEqual(payload["version"], "1.0.0")
        self.assertIn("balance-check", payload["engines"])

    def test_unknown_command(self):
        result = run("nope")
        self.assertEqual(result.returncode, 2)


class PermutedBlockCliTests(unittest.TestCase):
    def test_writes_schedule_and_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule = os.path.join(directory, "schedule.csv")
            result = run(
                "permuted-block",
                "--arms", "Control:1,Treatment:1",
                "--n", "20",
                "--seed", "20261212",
                "--out", schedule,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(os.path.exists(schedule))
            self.assertTrue(os.path.exists(os.path.join(directory, "schedule.receipt.json")))
            with open(schedule, encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 20)
        self.assertEqual({row["arm"] for row in rows}, {"Control", "Treatment"})

    def test_stratified_and_variable_blocks(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule = os.path.join(directory, "schedule.csv")
            result = run(
                "permuted-block",
                "--arms", "A:1,B:1",
                "--n", "12",
                "--block-sizes", "4,6",
                "--strata", "site=S1,S2;sex=F,M",
                "--seed", "s",
                "--out", schedule,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(schedule, encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 48)
        self.assertEqual(len({(row["site"], row["sex"]) for row in rows}), 4)

    def test_json_output(self):
        result = run(
            "permuted-block", "--arms", "A:1,B:1", "--n", "8", "--seed", "s", "--json"
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        payload = json.loads(result.stdout)
        self.assertEqual(payload["engine"], "permuted-block")
        self.assertEqual(len(payload["rows"]), 8)
        self.assertEqual(payload["schedule_sha256"], payload["schedule_sha256"].lower())

    def test_envelopes(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule = os.path.join(directory, "schedule.csv")
            envelopes = os.path.join(directory, "envelopes.md")
            result = run(
                "permuted-block", "--arms", "A:1,B:1", "--n", "8",
                "--seed", "s", "--out", schedule, "--envelopes", envelopes,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(envelopes, encoding="utf-8") as handle:
                text = handle.read()
        self.assertIn("Envelope 0001", text)
        self.assertIn("CONFIDENTIAL", text)
        self.assertIn("Allocation:", text)

    def test_per_block_script(self):
        result = run(
            "permuted-block", "--arms", "A:1,B:1", "--n", "8", "--seed", "s", "--r-code"
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("blockrand", result.stdout)
        self.assertIn("set.seed", result.stdout)

    def test_no_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule = os.path.join(directory, "schedule.csv")
            result = run(
                "permuted-block", "--arms", "A:1,B:1", "--n", "8",
                "--seed", "s", "--out", schedule, "--no-receipt",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertFalse(os.path.exists(os.path.join(directory, "schedule.receipt.json")))

    def test_receipt_without_out_fails(self):
        result = run(
            "permuted-block", "--arms", "A:1,B:1", "--n", "8",
            "--seed", "s", "--receipt", "/tmp/x.json",
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("requires --out", result.stderr)

    def test_missing_seed(self):
        result = run("permuted-block", "--arms", "A:1,B:1", "--n", "8")
        self.assertEqual(result.returncode, 2)

    def test_bad_ratio(self):
        result = run("permuted-block", "--arms", "A:1", "--n", "8", "--seed", "s")
        self.assertEqual(result.returncode, 2)
        self.assertIn("at least two arms", result.stderr)

    def test_missing_output_directory(self):
        result = run(
            "permuted-block", "--arms", "A:1,B:1", "--n", "8", "--seed", "s",
            "--out", "/nonexistent/directory/schedule.csv",
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("output directory", result.stderr)


class SimpleCliTests(unittest.TestCase):
    def test_json_allocation_test(self):
        result = run("simple", "--arms", "A:1,B:2", "--n", "100", "--seed", "s", "--json")
        payload = json.loads(result.stdout)
        test = payload["summary"]["allocation_test"]
        self.assertEqual(test["df"], 1)
        self.assertIn("chi2", test)
        self.assertEqual(test["chi2"], test["statistic"])
        self.assertGreaterEqual(test["p_value"], 0.0)
        self.assertLessEqual(test["p_value"], 1.0)
        self.assertIsNotNone(test["exact_binomial_p"])

    def test_writes_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule = os.path.join(directory, "simple.csv")
            result = run(
                "simple", "--arms", "A:1,B:1", "--n", "10", "--seed", "s", "--out", schedule
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            receipt_path = os.path.join(directory, "simple.receipt.json")
            self.assertTrue(os.path.exists(receipt_path))
            with open(receipt_path, encoding="utf-8") as handle:
                receipt = json.load(handle)
        self.assertEqual(receipt["engine"], "simple")

    def test_r_code(self):
        result = run("simple", "--arms", "A:1,B:1", "--n", "10", "--seed", "s", "--r-code")
        self.assertEqual(result.returncode, 0)
        self.assertIn("sample(", result.stdout)


class MinimizationCliTests(unittest.TestCase):
    def test_generation_and_verification(self):
        with tempfile.TemporaryDirectory() as directory:
            log_path = os.path.join(directory, "log.csv")
            result = run(
                "minimization",
                "--input", ENROLLMENT,
                "--factors", "age_grp,stage,site",
                "--arms", "A:1,B:1",
                "--seed", "20261212",
                "--out", log_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(os.path.exists(os.path.join(directory, "log.receipt.json")))
            verify = run(
                "verify-receipt",
                "--schedule", log_path,
                "--receipt", os.path.join(directory, "log.receipt.json"),
                "--seed", "20261212",
                "--input", ENROLLMENT,
            )
        self.assertEqual(verify.returncode, 0, verify.stdout + verify.stderr)
        self.assertIn("VERIFIED", verify.stdout)

    def test_json_summary(self):
        result = run(
            "minimization", "--input", ENROLLMENT,
            "--factors", "site,stage", "--arms", "A:1,B:1", "--seed", "s", "--json",
        )
        payload = json.loads(result.stdout)
        self.assertEqual(payload["engine"], "minimization")
        self.assertEqual(payload["summary"]["total"], 120)

    def test_unequal_ratio_rejected(self):
        result = run(
            "minimization", "--input", ENROLLMENT,
            "--factors", "site", "--arms", "A:1,B:2", "--seed", "s",
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("equal arm weights", result.stderr)

    def test_missing_input(self):
        result = run(
            "minimization", "--input", "/nonexistent.csv",
            "--factors", "site", "--arms", "A:1,B:1", "--seed", "s",
        )
        self.assertEqual(result.returncode, 2)


class BalanceCliTests(unittest.TestCase):
    def test_text(self):
        result = run(
            "balance-check", "--input", BASELINE,
            "--continuous", "age,bmi", "--categorical", "sex,stage",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("max |SMD|", result.stdout)
        self.assertIn("age", result.stdout)

    def test_json(self):
        result = run(
            "balance-check", "--input", BASELINE,
            "--continuous", "age", "--categorical", "sex", "--json",
        )
        payload = json.loads(result.stdout)
        self.assertEqual(payload["n"], 180)
        self.assertIn("summary", payload)

    def test_svg(self):
        with tempfile.TemporaryDirectory() as directory:
            svg = os.path.join(directory, "love.svg")
            result = run(
                "balance-check", "--input", BASELINE,
                "--continuous", "age,bmi", "--categorical", "sex", "--svg", svg,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(os.path.exists(svg))
            with open(svg, encoding="utf-8") as handle:
                text = handle.read()
        self.assertTrue(text.startswith("<?xml"))

    def test_reference_arm(self):
        result = run(
            "balance-check", "--input", BASELINE, "--continuous", "age",
            "--reference", "A", "--json",
        )
        payload = json.loads(result.stdout)
        self.assertEqual(len(payload["continuous"][0]["comparisons"]), 2)

    def test_r_code(self):
        result = run(
            "balance-check", "--input", BASELINE, "--continuous", "age",
            "--categorical", "sex", "--r-code",
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("cobalt", result.stdout)
        self.assertIn("tableone", result.stdout)


class VerifyCliTests(unittest.TestCase):
    def _make(self, directory, seed="s"):
        schedule = os.path.join(directory, "schedule.csv")
        result = run(
            "permuted-block", "--arms", "A:1,B:1", "--n", "12",
            "--seed", seed, "--out", schedule,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        return schedule, os.path.join(directory, "schedule.receipt.json")

    def test_verified_exit_zero(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule, receipt = self._make(directory)
            result = run("verify-receipt", "--schedule", schedule, "--receipt", receipt, "--seed", "s")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("VERIFIED", result.stdout)

    def test_tamper_exit_one(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule, receipt = self._make(directory)
            with open(schedule, encoding="utf-8") as handle:
                text = handle.read()
            with open(schedule, "w", encoding="utf-8") as handle:
                handle.write(text.replace(",A\n", ",B\n", 1))
            result = run("verify-receipt", "--schedule", schedule, "--receipt", receipt)
        self.assertEqual(result.returncode, 1)
        self.assertIn("VERIFICATION FAILED", result.stdout)

    def test_wrong_seed_exit_one(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule, receipt = self._make(directory)
            result = run("verify-receipt", "--schedule", schedule, "--receipt", receipt, "--seed", "wrong")
        self.assertEqual(result.returncode, 1)

    def test_json_report(self):
        with tempfile.TemporaryDirectory() as directory:
            schedule, receipt = self._make(directory)
            result = run("verify-receipt", "--schedule", schedule, "--receipt", receipt, "--json")
        payload = json.loads(result.stdout)
        self.assertTrue(payload["ok"])
        self.assertIn("checks", payload)


class ConsortCliTests(unittest.TestCase):
    def _receipt(self, directory):
        schedule = os.path.join(directory, "schedule.csv")
        result = run(
            "permuted-block", "--arms", "A:1,B:1", "--n", "8",
            "--seed", "s", "--out", schedule,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        return os.path.join(directory, "schedule.receipt.json")

    def test_markdown(self):
        with tempfile.TemporaryDirectory() as directory:
            receipt = self._receipt(directory)
            result = run("consort-summary", "--receipt", receipt)
        self.assertEqual(result.returncode, 0)
        self.assertIn("Randomization and allocation concealment", result.stdout)
        self.assertIn("CONSORT 2010", result.stdout)

    def test_json(self):
        with tempfile.TemporaryDirectory() as directory:
            receipt = self._receipt(directory)
            result = run("consort-summary", "--receipt", receipt, "--format", "json")
        payload = json.loads(result.stdout)
        self.assertEqual(payload["schema"], "clinical-rand-consort/1")
        self.assertIn("paragraph", payload)

    def test_out_file(self):
        with tempfile.TemporaryDirectory() as directory:
            receipt = self._receipt(directory)
            out = os.path.join(directory, "consort.md")
            result = run("consort-summary", "--receipt", receipt, "--out", out)
            self.assertEqual(result.returncode, 0)
            self.assertTrue(os.path.exists(out))

    def test_missing_receipt(self):
        result = run("consort-summary", "--receipt", "/nonexistent/receipt.json")
        self.assertEqual(result.returncode, 2)


class RCodeCommandTests(unittest.TestCase):
    def test_minimization(self):
        result = run("r-code", "--engine", "minimization", "--factors", "site,stage")
        self.assertEqual(result.returncode, 0)
        self.assertIn("assign_participant", result.stdout)

    def test_permuted_block(self):
        result = run(
            "r-code", "--engine", "permuted-block", "--arms", "A:1,B:1",
            "--block-sizes", "4,6", "--strata", "site=S1,S2",
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("expand.grid", result.stdout)


if __name__ == "__main__":
    unittest.main()
