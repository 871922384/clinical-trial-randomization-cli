import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from clinical_rand_cli.balance import balance_check
from clinical_rand_cli.minimization import candidate_score, imbalance_score
from clinical_rand_cli.parsing import load_records
from clinical_rand_cli.stats import (
    chi2_gof,
    chi2_independence,
    mean,
    sample_variance,
    smd_binary,
    smd_continuous,
)

ROOT = Path(__file__).resolve().parents[1]
BASELINE = ROOT / "examples" / "synthetic_baseline.csv"
R_SCRIPT = ROOT / "examples" / "r_cross_check.R"
TOLERANCE = 1e-10

FROZEN = {
    "r_version": "4.6.1",
    "continuous_smd": {
        "A:age": -0.45857847421436154,
        "A:bmi": 0.71143912157159284,
        "A:sbp": 0.18898437599966741,
        "B:age": -0.26484191590308614,
        "B:bmi": 0.21793405056352633,
        "B:sbp": -0.11353038484828963,
        "C:age": 0.75356242286124608,
        "C:bmi": -0.99616678685434146,
        "C:sbp": -0.074274879299388627,
    },
    "binary_smd": {
        "A:sex=M": 0.3947080361602151,
        "B:sex=M": -0.32081507030863543,
        "C:sex=M": -0.066852627046487534,
        "A:smoker=Y": 0.34077710054823879,
        "B:smoker=Y": 0.0,
        "C:smoker=Y": -0.36514837167011072,
        "A:stage=II": 0.44394205489563182,
        "B:stage=II": -0.43170875216687504,
        "C:stage=II": -0.016737720325424001,
        "A:stage=III": 0.27885569326658016,
        "B:stage=III": 0.16777793440639047,
        "C:stage=III": -0.48666426339228758,
    },
    "chi2_gof": {
        "equal": {"statistic": 1.8999999999999999, "df": 2, "p_value": 0.38674102345450123},
        "weighted": {"statistic": 1.0416666666666667, "df": 2, "p_value": 0.59402532055363511},
    },
    "chi2_independence": {
        "sex": {"statistic": 6.7519562787231395, "df": 2, "p_value": 0.034184664587136177},
        "stage": {"statistic": 28.497682926829267, "df": 4, "p_value": 9.8865240729283915e-06},
        "smoker": {"statistic": 6.4000000000000004, "df": 2, "p_value": 0.040762203978366211},
    },
    "minimization": {
        "f1:candidate:A:range": 4.0,
        "f1:candidate:A:variance": 8.6666666666666679,
        "f1:candidate:B:range": 2.0,
        "f1:candidate:B:variance": 2.6666666666666665,
        "f1:candidate:C:range": 3.0,
        "f1:candidate:C:variance": 4.666666666666667,
        "f1:observed:range": 3.0,
        "f1:observed:variance": 4.666666666666667,
        "f2:candidate:A:range": 2.0,
        "f2:candidate:A:variance": 2.6666666666666665,
        "f2:candidate:B:range": 4.0,
        "f2:candidate:B:variance": 8.6666666666666679,
        "f2:candidate:C:range": 4.0,
        "f2:candidate:C:variance": 8.6666666666666679,
        "f2:observed:range": 3.0,
        "f2:observed:variance": 6.0,
    },
}


class RCrossCheckTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows, _ = load_records(str(BASELINE))
        cls.arms = sorted({row["arm"] for row in cls.rows})

    def assertClose(self, observed, expected, label):
        self.assertLessEqual(abs(observed - expected), TOLERANCE, f"{label}: {observed} vs {expected}")

    def test_continuous_smd(self):
        for arm in self.arms:
            group = [row for row in self.rows if row["arm"] == arm]
            rest = [row for row in self.rows if row["arm"] != arm]
            for variable in ("age", "bmi", "sbp"):
                values_a = [float(row[variable]) for row in group]
                values_b = [float(row[variable]) for row in rest]
                observed = smd_continuous(
                    mean(values_a),
                    sample_variance(values_a),
                    mean(values_b),
                    sample_variance(values_b),
                )
                self.assertClose(
                    observed,
                    FROZEN["continuous_smd"][f"{arm}:{variable}"],
                    f"{arm}:{variable}",
                )

    def test_binary_smd(self):
        specs = [("sex", "M"), ("smoker", "Y"), ("stage", "II"), ("stage", "III")]
        for arm in self.arms:
            group = [row for row in self.rows if row["arm"] == arm]
            rest = [row for row in self.rows if row["arm"] != arm]
            for variable, level in specs:
                p_a = sum(row[variable] == level for row in group) / len(group)
                p_b = sum(row[variable] == level for row in rest) / len(rest)
                observed = smd_binary(p_a, p_b)
                self.assertClose(
                    observed,
                    FROZEN["binary_smd"][f"{arm}:{variable}={level}"],
                    f"{arm}:{variable}={level}",
                )

    def test_chi2_gof_equal(self):
        result = chi2_gof([52, 61, 67], [1 / 3, 1 / 3, 1 / 3])
        self.assertClose(result["statistic"], FROZEN["chi2_gof"]["equal"]["statistic"], "gof equal statistic")
        self.assertClose(result["p_value"], FROZEN["chi2_gof"]["equal"]["p_value"], "gof equal p")
        self.assertEqual(result["df"], 2)

    def test_chi2_gof_weighted(self):
        result = chi2_gof([20, 45, 55], [1 / 6, 2 / 6, 3 / 6])
        self.assertClose(
            result["statistic"], FROZEN["chi2_gof"]["weighted"]["statistic"], "gof weighted statistic"
        )
        self.assertClose(result["p_value"], FROZEN["chi2_gof"]["weighted"]["p_value"], "gof weighted p")

    def test_chi2_independence(self):
        tables = {
            "sex": ["F", "M"],
            "stage": ["I", "II", "III"],
            "smoker": ["N", "Y"],
        }
        for variable, levels in tables.items():
            table = [
                [
                    sum(1 for row in self.rows if row[variable] == level and row["arm"] == arm)
                    for arm in self.arms
                ]
                for level in levels
            ]
            result = chi2_independence(table)
            frozen = FROZEN["chi2_independence"][variable]
            self.assertClose(result["statistic"], frozen["statistic"], f"{variable} statistic")
            self.assertClose(result["p_value"], frozen["p_value"], f"{variable} p")
            self.assertEqual(result["df"], frozen["df"])

    def test_minimization_range(self):
        counts = {"f1": {"A": 5, "B": 2, "C": 3}, "f2": {"A": 1, "B": 4, "C": 4}}
        for name, values in counts.items():
            self.assertClose(
                imbalance_score(values, "range"), FROZEN["minimization"][f"{name}:observed:range"], name
            )
            for arm in self.arms:
                self.assertClose(
                    candidate_score(values, arm, "range"),
                    FROZEN["minimization"][f"{name}:candidate:{arm}:range"],
                    f"{name}:{arm}",
                )

    def test_minimization_variance(self):
        counts = {"f1": {"A": 5, "B": 2, "C": 3}, "f2": {"A": 1, "B": 4, "C": 4}}
        for name, values in counts.items():
            self.assertClose(
                imbalance_score(values, "variance"),
                FROZEN["minimization"][f"{name}:observed:variance"],
                name,
            )
            for arm in self.arms:
                self.assertClose(
                    candidate_score(values, arm, "variance"),
                    FROZEN["minimization"][f"{name}:candidate:{arm}:variance"],
                    f"{name}:{arm}",
                )

    def test_balance_check_matches_r(self):
        result = balance_check(
            self.rows,
            arm_col="arm",
            continuous=["age", "bmi", "sbp"],
            categorical=["sex", "stage", "smoker"],
        )
        for item in result["continuous"]:
            for comparison in item["comparisons"]:
                key = f"{comparison['arm']}:{item['name']}"
                self.assertClose(comparison["smd"], FROZEN["continuous_smd"][key], key)
        for item in result["categorical"]:
            for comparison in item["comparisons"]:
                key = f"{comparison['arm']}:{item['name']}={comparison['level']}"
                if key in FROZEN["binary_smd"]:
                    self.assertClose(comparison["smd"], FROZEN["binary_smd"][key], key)

    def test_script_uses_base_r_only(self):
        text = R_SCRIPT.read_text(encoding="utf-8")
        self.assertNotIn("library(", text)
        self.assertNotIn("require(", text)
        self.assertIn("R.version", text)

    def test_docs_record_tolerance(self):
        text = (ROOT / "docs" / "r-crosscheck.md").read_text(encoding="utf-8")
        self.assertIn("1.776e-15", text)
        self.assertIn("1e-10", text)
        self.assertIn("4.6.1", text)

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript is not installed")
    def test_live_r_version_and_frozen_agreement(self):
        with tempfile.TemporaryDirectory() as directory:
            output = os.path.join(directory, "r.json")
            completed = subprocess.run(
                ["Rscript", str(R_SCRIPT), output],
                cwd=str(ROOT),
                capture_output=True,
                text=True,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            with open(output, encoding="utf-8") as handle:
                payload = json.load(handle)
        self.assertTrue(payload["r_version"].startswith("4.6"), payload["r_version"])
        for key, value in FROZEN["continuous_smd"].items():
            self.assertLessEqual(abs(payload["continuous_smd"][key] - value), 1e-12, key)
        for key, value in FROZEN["binary_smd"].items():
            self.assertLessEqual(abs(payload["binary_smd"][key] - value), 1e-12, key)


if __name__ == "__main__":
    unittest.main()
