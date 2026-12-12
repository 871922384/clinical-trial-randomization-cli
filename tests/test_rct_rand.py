"""End-to-end tests for clinical-trial-randomization-cli.

Run with::

    python3 -m unittest discover -s tests -v
"""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from rct_rand import (  # noqa: E402
    build_manifest,
    manifest_json,
    minimize,
    permuted_block,
    render_allocation_csv,
    render_audit_markdown,
    render_balance_svg,
    simple,
    stratified_block,
    verify_allocation,
)
from rct_rand.audit import chi_square_independence, fisher_exact_2x2  # noqa: E402
from rct_rand.demo import build_gallery, stratified_demo  # noqa: E402
from rct_rand.rng import SplitMix64, derive_seed  # noqa: E402

SITEMAP_DIR = Path("/Users/rex/code/astro_junshian/site-icon18/dist/jikeyan")
DATA_FILE = ROOT / "data" / "synthetic_enrollment_demo.csv"
ENV = dict(os.environ, PYTHONPATH=str(SRC))


def load_rows() -> list[dict[str, str]]:
    with DATA_FILE.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def max_marginal_imbalance(assignments, rows, factors, arms, ratio) -> float:
    worst = 0.0
    for factor in factors:
        for level in sorted({row[factor] for row in rows}):
            counts = Counter(
                item.arm
                for item, row in zip(assignments, rows)
                if row[factor] == level
            )
            values = [counts[arm] / share for arm, share in zip(arms, ratio)]
            worst = max(worst, max(values) - min(values))
    return worst


class RngTests(unittest.TestCase):
    def test_known_splitmix64_vector(self) -> None:
        rng = SplitMix64(0)
        self.assertEqual(rng.next_u64(), 16294208416658607535)
        self.assertEqual(rng.next_u64(), 7960286522194355700)

    def test_same_seed_same_stream_and_labels_matter(self) -> None:
        first = [SplitMix64(7).next_u64() for _ in range(1)]
        self.assertEqual(first[0], SplitMix64(7).next_u64())
        self.assertNotEqual(SplitMix64(7).next_u64(), SplitMix64(8).next_u64())
        self.assertNotEqual(derive_seed(7, "stratum", "C1"), derive_seed(7, "stratum", "C2"))
        self.assertEqual(derive_seed(7, "stratum", "C1"), derive_seed(7, "stratum", "C1"))

    def test_randbelow_within_bounds_and_shuffle_permutes(self) -> None:
        rng = SplitMix64(11)
        draws = [rng.randbelow(3) for _ in range(300)]
        self.assertTrue(all(0 <= value < 3 for value in draws))
        self.assertEqual(set(draws), {0, 1, 2})
        items = list(range(20))
        rng.shuffle(items)
        self.assertEqual(sorted(items), list(range(20)))


class SimpleTests(unittest.TestCase):
    def test_deterministic_and_respects_ratio_in_expectation(self) -> None:
        first = simple(300, ["A", "B"], [2, 1], seed=42)
        second = simple(300, ["A", "B"], [2, 1], seed=42)
        self.assertEqual(render_allocation_csv(first), render_allocation_csv(second))
        counts = Counter(item.arm for item in first.assignments)
        self.assertGreater(counts["A"], counts["B"])
        self.assertGreater(counts["A"], 160)
        self.assertLess(counts["A"], 240)

    def test_different_seed_changes_sequence(self) -> None:
        a = render_allocation_csv(simple(60, ["A", "B"], [1, 1], seed=1))
        b = render_allocation_csv(simple(60, ["A", "B"], [1, 1], seed=2))
        self.assertNotEqual(a, b)

    def test_invalid_ratio_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            simple(10, ["A", "B"], [1, 1, 1])
        with self.assertRaises(ValueError):
            simple(10, ["A", "B"], [1, 0])

    def test_zero_participants_manifest(self) -> None:
        result = simple(0, ["A", "B"], [1, 1], seed=1)
        text = render_allocation_csv(result)
        manifest = build_manifest(result, text, "empty.csv")
        self.assertEqual(manifest["n"], 0)
        self.assertEqual(verify_allocation(text, manifest)["ok"], True)


class PermutedBlockTests(unittest.TestCase):
    def _check_blocks(self, result) -> None:
        ratio = result.ratio
        total = sum(ratio)
        by_block: dict[int, list] = {}
        for item in result.assignments:
            by_block.setdefault(item.block_id, []).append(item)
        for block_id, items in by_block.items():
            planned = items[0].block_size
            if len(items) != planned:
                continue  # truncated final block
            counts = Counter(item.arm for item in items)
            self.assertTrue(
                all(counts[arm] * total == planned * share for arm, share in zip(result.arms, ratio)),
                msg=f"block {block_id} violates ratio: {counts}",
            )

    def test_every_complete_block_is_exact(self) -> None:
        cases = [
            (["A", "B"], [1, 1], [4, 6, 8], 97),
            (["A", "B"], [2, 1], [6, 9], 100),
            (["A", "B", "C"], [1, 1, 1], [3, 6, 9], 95),
        ]
        for arms, ratio, sizes, n in cases:
            with self.subTest(arms=arms, ratio=ratio, sizes=sizes):
                result = permuted_block(n, arms, ratio, sizes, seed=5)
                self.assertEqual(len(result.assignments), n)
                self._check_blocks(result)
                self.assertTrue(all(block["exact_ratio"] for block in result.blocks if block["complete"]))

    def test_randomised_block_sizes_are_used(self) -> None:
        result = permuted_block(120, ["A", "B"], [1, 1], [4, 6, 8], seed=9)
        sizes = {block["planned_size"] for block in result.blocks}
        self.assertGreater(len(sizes), 1)
        self.assertTrue(sizes.issubset({4, 6, 8}))

    def test_truncated_last_block_is_flagged(self) -> None:
        result = permuted_block(13, ["A", "B"], [1, 1], [6], seed=3)
        self.assertEqual(len(result.assignments), 13)
        self.assertEqual(len(result.blocks), 3)
        self.assertFalse(result.blocks[-1]["complete"])
        self.assertEqual(result.blocks[-1]["allocated"], 1)
        self.assertIsNone(build_manifest(result, render_allocation_csv(result), "x.csv")["blocks"][-1]["exact_ratio"])

    def test_block_size_must_match_ratio_total(self) -> None:
        with self.assertRaises(ValueError):
            permuted_block(20, ["A", "B", "C"], [1, 1, 1], [4], seed=1)


class StratifiedTests(unittest.TestCase):
    def test_unique_ids_and_exact_balance_in_every_stratum(self) -> None:
        result = stratified_block(
            {"center": ["C1", "C2", "C3"], "risk": ["low", "high"]},
            n_per_stratum=30,
            arms=["A", "B"],
            ratio=[2, 1],
            block_sizes=[6, 9],
            seed=99,
        )
        self.assertEqual(len(result.assignments), 180)
        self.assertEqual(len({item.subject_id for item in result.assignments}), 180)
        self.assertEqual(len({item.order for item in result.assignments}), 180)
        by_stratum: dict[str, Counter] = {}
        for item in result.assignments:
            by_stratum.setdefault(item.stratum, Counter())[item.arm] += 1
        self.assertEqual(len(by_stratum), 6)
        for counts in by_stratum.values():
            self.assertEqual((counts["A"], counts["B"]), (20, 10))

        manifest = build_manifest(result, render_allocation_csv(result), "s.csv")
        self.assertTrue(all(row["target_ratio_met"] for row in manifest["strata"]))
        self.assertEqual(manifest["balance"]["statistic"], 0.0)
        self.assertEqual(manifest["balance"]["p_value"], 1.0)

    def test_strata_are_deterministic_and_independent(self) -> None:
        first = stratified_block({"center": ["C1", "C2"]}, 20, ["A", "B"], [1, 1], [4], seed=8)
        second = stratified_block({"center": ["C1", "C2"]}, 20, ["A", "B"], [1, 1], [4], seed=8)
        self.assertEqual(render_allocation_csv(first), render_allocation_csv(second))
        c1 = [item.arm for item in first.assignments if item.stratum == "center=C1"]
        c2 = [item.arm for item in first.assignments if item.stratum == "center=C2"]
        self.assertNotEqual(c1, c2)

    def test_duplicate_or_single_level_strata_rejected(self) -> None:
        with self.assertRaises(ValueError):
            stratified_block({"center": ["C1"]}, 10, ["A", "B"], [1, 1], [4], seed=1)
        with self.assertRaises(ValueError):
            stratified_block({"center": ["C1", "C1"]}, 10, ["A", "B"], [1, 1], [4], seed=1)


class MinimizationTests(unittest.TestCase):
    factors = ["center", "risk", "age_group"]

    def test_deterministic(self) -> None:
        rows = load_rows()
        first = minimize(rows, self.factors, ["A", "B"], [1, 1], 0.75, 17)
        second = minimize(rows, self.factors, ["A", "B"], [1, 1], 0.75, 17)
        self.assertEqual(render_allocation_csv(first), render_allocation_csv(second))

    def test_reduces_marginal_imbalance_against_simple_randomization(self) -> None:
        rows = load_rows()
        minimized = []
        randomized = []
        for seed in range(1, 41):
            result = minimize(rows, self.factors, ["A", "B"], [1, 1], 0.75, seed)
            minimized.append(
                max_marginal_imbalance(result.assignments, rows, self.factors, ["A", "B"], [1, 1])
            )
            baseline = simple(len(rows), ["A", "B"], [1, 1], seed)
            randomized.append(
                max_marginal_imbalance(baseline.assignments, rows, self.factors, ["A", "B"], [1, 1])
            )
        mean_min = sum(minimized) / len(minimized)
        mean_simple = sum(randomized) / len(randomized)
        self.assertLess(mean_min, 0.5 * mean_simple, msg=f"{mean_min} vs {mean_simple}")
        self.assertLess(max(minimized), max(randomized))

    def test_conservative_p_bias_stays_closer_to_balanced(self) -> None:
        rows = load_rows()
        relaxed = minimize(rows, self.factors, ["A", "B"], [1, 1], 0.55, 4)
        strict = minimize(rows, self.factors, ["A", "B"], [1, 1], 0.95, 4)
        relaxed_imbalance = max_marginal_imbalance(
            relaxed.assignments, rows, self.factors, ["A", "B"], [1, 1]
        )
        strict_imbalance = max_marginal_imbalance(
            strict.assignments, rows, self.factors, ["A", "B"], [1, 1]
        )
        self.assertLessEqual(strict_imbalance, relaxed_imbalance)

    def test_invalid_parameters_rejected(self) -> None:
        rows = load_rows()
        with self.assertRaises(ValueError):
            minimize(rows, self.factors, ["A", "B"], [1, 1], 0.5, 1)
        with self.assertRaises(ValueError):
            minimize(rows, ["not_a_column"], ["A", "B"], [1, 1], 0.75, 1)


class AuditTests(unittest.TestCase):
    def test_manifest_roundtrip_for_block_and_minimization(self) -> None:
        block = permuted_block(61, ["A", "B"], [2, 1], [6, 9], seed=21)
        block_csv = render_allocation_csv(block)
        block_manifest = build_manifest(block, block_csv, "block.csv")
        report = verify_allocation(block_csv, block_manifest)
        self.assertTrue(report["ok"], msg=report)

        rows = load_rows()
        minimized = minimize(rows, ["center", "risk", "age_group"], ["A", "B"], [1, 1], 0.75, 21)
        minimize_csv = render_allocation_csv(minimized)
        minimize_manifest = build_manifest(minimized, minimize_csv, "min.csv")
        report = verify_allocation(minimize_csv, minimize_manifest)
        self.assertTrue(report["ok"], msg=report)

    def test_single_byte_tamper_breaks_sha256(self) -> None:
        result = stratified_demo()
        text = render_allocation_csv(result)
        manifest = build_manifest(result, text, "demo.csv")
        tampered = text.replace(",A\n", ",B\n", 1)
        self.assertNotEqual(tampered, text)
        report = verify_allocation(tampered, manifest)
        self.assertFalse(report["ok"])
        self.assertTrue(any("SHA-256 mismatch" in error for error in report["errors"]))

    def test_chi_square_matches_known_values(self) -> None:
        perfect = chi_square_independence([[20, 10], [20, 10], [20, 10]])
        self.assertEqual(perfect["df"], 2)
        self.assertAlmostEqual(float(perfect["statistic"]), 0.0, places=12)
        self.assertAlmostEqual(float(perfect["p_value"]), 1.0, places=12)

        table = [[10, 20, 30], [20, 10, 15]]
        result = chi_square_independence(table)
        self.assertEqual(result["df"], 2)
        self.assertGreater(float(result["statistic"]), 0.0)
        self.assertGreater(float(result["p_value"]), 0.0)
        self.assertLess(float(result["p_value"]), 1.0)

    def test_fisher_exact_is_exact_and_bounded(self) -> None:
        result = fisher_exact_2x2([[10, 20], [20, 10]])
        self.assertGreater(float(result["p_value"]), 0.0)
        self.assertLess(float(result["p_value"]), 0.05)
        symmetric = fisher_exact_2x2([[20, 10], [20, 10]])
        self.assertAlmostEqual(float(symmetric["p_value"]), 1.0, places=12)

    def test_manifest_json_is_sorted_and_quantized(self) -> None:
        result = simple(10, ["A", "B"], [1, 1], seed=2)
        manifest = build_manifest(result, render_allocation_csv(result), "x.csv")
        text = manifest_json(manifest)
        self.assertNotIn("NaN", text)
        self.assertNotIn("Infinity", text)
        self.assertTrue(text.endswith("\n"))
        reparsed = json.loads(text)
        self.assertEqual(reparsed["schema"], "rct-rand-audit/1.0")
        self.assertEqual(text, manifest_json(reparsed))

    def test_markdown_certificate_contains_audit_fields(self) -> None:
        result = permuted_block(30, ["A", "B"], [1, 1], [4, 6], seed=1)
        text = render_allocation_csv(result)
        manifest = build_manifest(result, text, "a.csv")
        markdown = render_audit_markdown(result, manifest, "a.csv")
        self.assertIn("Randomization Audit Certificate", markdown)
        self.assertIn(manifest["allocation"]["sha256"], markdown)
        self.assertIn("CONSORT methods draft", markdown)
        self.assertIn("synthetic_demo_only", markdown)


class SvgTests(unittest.TestCase):
    def test_svg_is_well_formed_and_deterministic(self) -> None:
        result = stratified_demo()
        text = render_allocation_csv(result)
        manifest = build_manifest(result, text, "demo.csv")
        first = render_balance_svg(result, manifest)
        second = render_balance_svg(result, manifest)
        self.assertEqual(first, second)
        root = ET.fromstring(first)
        self.assertTrue(root.tag.endswith("svg"))
        self.assertNotIn("NaN", first)
        self.assertNotIn("nan", first.lower())

    def test_gallery_matches_fresh_render(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            build_gallery(Path(tmp))
            for name in (
                "allocation_balance_demo.svg",
                "stratified_allocation_demo.csv",
                "audit_manifest_demo.json",
                "audit_certificate_demo.md",
            ):
                committed = (ROOT / "gallery" / name).read_bytes()
                fresh = (Path(tmp) / name).read_bytes()
                self.assertEqual(committed, fresh, msg=f"{name} drifted from the gallery")
            svg = ET.fromstring((ROOT / "gallery" / "allocation_balance_demo.svg").read_text())
            self.assertTrue(svg.tag.endswith("svg"))


class CliVerifyTests(unittest.TestCase):
    def _run(self, *args: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [sys.executable, "-m", "rct_rand", *args],
            cwd=ROOT,
            env=ENV,
            capture_output=True,
            text=True,
        )

    def test_verify_accepts_valid_and_rejects_tampered(self) -> None:
        result = stratified_block({"center": ["C1", "C2"]}, 20, ["A", "B"], [1, 1], [4, 6], seed=33)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            csv_path = tmp_path / "allocation.csv"
            manifest_path = tmp_path / "manifest.json"
            text = render_allocation_csv(result)
            csv_path.write_text(text, encoding="utf-8")
            manifest_path.write_text(
                manifest_json(build_manifest(result, text, "allocation.csv")), encoding="utf-8"
            )

            ok = self._run("verify", str(csv_path), "--manifest", str(manifest_path))
            self.assertEqual(ok.returncode, 0, msg=ok.stderr)
            self.assertIn("verification passed", ok.stdout)

            tampered = text.replace(",A\n", ",B\n", 1)
            csv_path.write_text(tampered, encoding="utf-8")
            bad = self._run("verify", str(csv_path), "--manifest", str(manifest_path))
            self.assertNotEqual(bad.returncode, 0)
            self.assertIn("SHA-256 mismatch", bad.stderr)
            self.assertIn("verification failed", bad.stderr)

    def test_cli_generates_verifyable_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            generated = self._run(
                "stratified",
                "--strata",
                "center=C1,C2;risk=low,high",
                "--n-per-stratum",
                "12",
                "--arms",
                "A,B",
                "--ratio",
                "2:1",
                "--block-sizes",
                "6,9",
                "--seed",
                "77",
                "--out-dir",
                tmp,
                "--certificate",
            )
            self.assertEqual(generated.returncode, 0, msg=generated.stderr)
            csv_path = Path(tmp) / "stratified_block_allocation.csv"
            manifest_path = Path(tmp) / "stratified_block_manifest.json"
            certificate = Path(tmp) / "stratified_block_audit.md"
            self.assertTrue(csv_path.exists())
            self.assertTrue(manifest_path.exists())
            self.assertTrue(certificate.exists())
            rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
            self.assertEqual(len(rows), 48)

            verified = self._run(
                "verify", str(csv_path), "--manifest", str(manifest_path), "--quiet"
            )
            self.assertEqual(verified.returncode, 0, msg=verified.stderr)


class RCrossCheckTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("Rscript"), "Rscript is not installed")
    def test_r_recomputes_counts_blocks_and_chi_square(self) -> None:
        result = stratified_block(
            {"center": ["C1", "C2", "C3"], "risk": ["low", "high"]},
            n_per_stratum=25,
            arms=["A", "B"],
            ratio=[2, 1],
            block_sizes=[6],
            seed=101,
        )
        text = render_allocation_csv(result)
        manifest = build_manifest(result, text, "r_check.csv")
        with tempfile.TemporaryDirectory() as tmp:
            csv_path = Path(tmp) / "r_check.csv"
            csv_path.write_text(text, encoding="utf-8")
            completed = subprocess.run(
                ["Rscript", str(ROOT / "examples" / "r_balance_check.R"), str(csv_path), "2:1"],
                capture_output=True,
                text=True,
            )
        self.assertEqual(completed.returncode, 0, msg=completed.stderr)
        payload = json.loads(completed.stdout.strip().splitlines()[-1])
        self.assertEqual(payload["rows"], 150)
        self.assertEqual(payload["duplicate_ids"], 0)
        self.assertEqual(payload["blocks_checked"], payload["blocks_ok"])
        self.assertGreater(payload["chi_square"], 0)
        self.assertAlmostEqual(
            payload["chi_square"], float(manifest["balance"]["statistic"]), places=8
        )
        self.assertAlmostEqual(
            payload["p_value"], float(manifest["balance"]["p_value"]), places=8
        )
        self.assertEqual(payload["df"], manifest["balance"]["df"])


class ComplianceTests(unittest.TestCase):
    BANNED = [
        r"\bJCR\b",
        r"中科院",
        r"影响因子",
        r"(?i)impact factor",
        r"Zotero",
        r"(?i)sci-?hub",
        r"(?i)paywall",
        r"付费墙",
        r"薪资",
        r"工资",
        r"(?i)\bsalary\b",
        r"医院官方",
        r"推荐用药",
        r"建议服用",
    ]

    def _publishable_files(self) -> list[Path]:
        files = [
            ROOT / "README.md",
            ROOT / "CITATION.cff",
            ROOT / "pyproject.toml",
            ROOT / "examples" / "r_balance_check.R",
            DATA_FILE,
        ]
        files.extend((ROOT / "src").rglob("*.py"))
        files.extend((ROOT / "gallery").glob("*"))
        return [path for path in files if path.exists() and path.is_file()]

    def test_no_forbidden_claims(self) -> None:
        for path in self._publishable_files():
            text = path.read_text(encoding="utf-8", errors="ignore")
            for pattern in self.BANNED:
                self.assertIsNone(
                    re.search(pattern, text),
                    msg=f"banned pattern {pattern!r} in {path.relative_to(ROOT)}",
                )

    def test_demo_data_is_explicitly_synthetic(self) -> None:
        rows = load_rows()
        self.assertEqual(len(rows), 180)
        self.assertTrue(all(row["data_origin"] == "synthetic_demo_only" for row in rows))
        self.assertEqual(len({row["subject_id"] for row in rows}), 180)
        self.assertEqual({row["center"] for row in rows}, {"C1", "C2", "C3"})
        self.assertEqual({row["risk"] for row in rows}, {"low", "high"})
        self.assertEqual({row["age_group"] for row in rows}, {"18-44", "45-64", "65+"})


class UrlGateTests(unittest.TestCase):
    URL_RE = re.compile(r"https://jikeyan\.cn[^\s\)\]\"'<>]+")

    @unittest.skipUnless(SITEMAP_DIR.exists(), "local jikeyan sitemap is not available")
    def test_every_jikeyan_url_exists_in_sitemap(self) -> None:
        known: set[str] = set()
        for sitemap in sorted(SITEMAP_DIR.glob("sitemap-*.xml")):
            known.update(re.findall(r"<loc>([^<]+)</loc>", sitemap.read_text(encoding="utf-8")))
        self.assertGreater(len(known), 1000)

        files = [ROOT / "README.md", ROOT / "CITATION.cff", ROOT / "pyproject.toml"]
        urls: set[str] = set()
        for path in files:
            if not path.exists():
                continue
            for match in self.URL_RE.findall(path.read_text(encoding="utf-8")):
                urls.add(match.rstrip(".,;"))
        self.assertGreater(len(urls), 5, msg="expected the docs to cite jikeyan resources")
        missing = sorted(url for url in urls if url not in known)
        self.assertEqual(missing, [], msg=f"fabricated jikeyan URLs: {missing}")


if __name__ == "__main__":
    unittest.main()
