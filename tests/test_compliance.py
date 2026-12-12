import ast
import csv
import os
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEXT_SUFFIXES = {".md", ".py", ".csv", ".yml", ".yaml", ".toml", ".cff", ".R", ".txt"}
SKIP_PARTS = {".git", "build", "dist", ".venv", "__pycache__"}

ALLOWED_JIKEYAN_URLS = {
    "https://jikeyan.cn/en/tools/",
    "https://jikeyan.cn/download/",
    "https://jikeyan.cn/en/",
    "https://global.jikeyan.cn/en/mesh/",
}

BANNED = [
    "journal citation reports",
    "impact factor",
    "sci-hub",
    "libgen",
    "中科院分区",
    "paywall",
    "jcr",
    "quartile",
    "sci-hub",
]


def text_files():
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        if any(part in SKIP_PARTS for part in path.parts):
            continue
        if path.suffix.lower() not in TEXT_SUFFIXES:
            continue
        yield path


def read(path):
    return path.read_text(encoding="utf-8")


class ComplianceTests(unittest.TestCase):
    def test_no_banned_claims(self):
        hits = []
        for path in text_files():
            if path.name == "test_compliance.py":
                continue
            lowered = read(path).lower()
            for term in BANNED:
                if term in lowered:
                    hits.append(f"{path.relative_to(ROOT)}: {term}")
        self.assertEqual(hits, [])

    def test_no_tomllib(self):
        hits = []
        for path in text_files():
            if path.name == "test_compliance.py":
                continue
            if path.suffix == ".py" and "tomllib" in read(path):
                hits.append(str(path.relative_to(ROOT)))
        self.assertEqual(hits, [])

    def test_readme_required_links(self):
        readme = read(ROOT / "README.md")
        for url in ALLOWED_JIKEYAN_URLS:
            self.assertIn(url, readme)
        for repo in (
            "jikeyan-research-mcp",
            "clinical-study-protocol-generator-cli",
            "clinical-research-latex-templates",
        ):
            self.assertIn(repo, readme)

    def test_jikeyan_urls_are_allowlisted(self):
        pattern = re.compile(r"https://[a-zA-Z0-9.-]*jikeyan\.cn[^\s)\"'<>\[\]\(]*")
        seen = set()
        for path in text_files():
            if path.name == "test_compliance.py":
                continue
            seen.update(pattern.findall(read(path)))
        self.assertEqual(sorted(seen - ALLOWED_JIKEYAN_URLS), [])

    def test_readme_has_synthetic_disclaimer(self):
        readme = read(ROOT / "README.md")
        self.assertIn("synthetic_demo_only", readme)
        self.assertIn("SYN-", readme)

    def test_example_ids_are_synthetic(self):
        for path in (ROOT / "examples").glob("*.csv"):
            with open(path, encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle)
                rows = list(reader)
            self.assertTrue(rows, path)
            id_column = reader.fieldnames[0]
            for row in rows:
                self.assertTrue(
                    row[id_column].startswith("SYN-"),
                    f"{path.name}: {row[id_column]}",
                )

    def test_no_direct_identifiers(self):
        forbidden = {"name", "mrn", "dob", "ssn", "address", "phone", "email"}
        for path in (ROOT / "examples").glob("*.csv"):
            with open(path, encoding="utf-8", newline="") as handle:
                header = next(csv.reader(handle))
            self.assertEqual({column.lower() for column in header} & forbidden, set())

    def test_pyproject_has_no_dependencies(self):
        text = read(ROOT / "pyproject.toml")
        self.assertIn("dependencies = []", text)
        self.assertIn('build-backend = "setuptools.build_meta"', text)
        self.assertIn('clinical-rand = "clinical_rand_cli.cli:main"', text)

    def test_license_is_mit(self):
        license_text = read(ROOT / "LICENSE")
        self.assertIn("MIT License", license_text)
        self.assertIn("WITHOUT WARRANTY", license_text)

    def test_runtime_imports_are_stdlib(self):
        allowed = set(sys.stdlib_module_names)
        local = {"clinical_rand_cli"}
        offenders = []
        for path in (ROOT / "src" / "clinical_rand_cli").glob("*.py"):
            tree = ast.parse(read(path))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        root = alias.name.split(".")[0]
                        if root not in allowed and root not in local:
                            offenders.append(f"{path.name}: {alias.name}")
                elif isinstance(node, ast.ImportFrom):
                    if node.level:
                        continue
                    root = (node.module or "").split(".")[0]
                    if root not in allowed and root not in local:
                        offenders.append(f"{path.name}: {node.module}")
        self.assertEqual(offenders, [])

    def test_at_least_150_tests(self):
        count = 0
        for path in (ROOT / "tests").glob("test_*.py"):
            count += len(re.findall(r"^\s+def test_", read(path), flags=re.MULTILINE))
        self.assertGreaterEqual(count, 150, f"only found {count} tests")

    def test_no_clinical_advice_language(self):
        patterns = [
            r"\bprescrib",
            r"\bdosage\b",
            r"\bstart(ing)? (the )?treatment\b",
            r"\bclinical recommendation",
        ]
        hits = []
        for path in text_files():
            if path.name == "test_compliance.py":
                continue
            text = read(path).lower()
            for pattern in patterns:
                if re.search(pattern, text):
                    hits.append(f"{path.relative_to(ROOT)}: {pattern}")
        self.assertEqual(hits, [])

    def test_data_files_have_disclaimer_doc(self):
        self.assertTrue((ROOT / "examples" / "README.md").exists())
        text = read(ROOT / "examples" / "README.md")
        self.assertIn("synthetic", text.lower())

    def test_no_env_or_secret_files(self):
        suspicious = [
            path.name
            for path in ROOT.rglob("*")
            if path.is_file() and path.suffix in {".pem", ".key"} and ".git" not in path.parts
        ]
        self.assertEqual(suspicious, [])


if __name__ == "__main__":
    unittest.main()
