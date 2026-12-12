import unittest

from clinical_rand_cli.consort import consort_summary, render_markdown
from clinical_rand_cli.errors import ClinicalRandError


def receipt(engine, parameters, total=40):
    return {
        "schema": "clinical-rand-receipt/1",
        "tool": {"name": "clinical-rand", "version": "1.0.0"},
        "engine": engine,
        "parameters": parameters,
        "seed_commitment_sha256": "a" * 64,
        "artifact": {"sha256": "b" * 64},
        "allocations": {"total": total, "by_arm": {}},
    }


BLOCK_PARAMETERS = {
    "arms": [
        {"name": "Control", "weight": 1},
        {"name": "Treatment", "weight": 1},
    ],
    "ratio": "Control:1,Treatment:1",
    "n_per_stratum": 20,
    "block_sizes": [4, 6],
    "strata": [{"name": "site", "levels": ["S1", "S2"]}],
}


class ConsortSummaryTests(unittest.TestCase):
    def test_permuted_block_paragraph(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS, total=80))
        paragraph = summary["paragraph"]
        self.assertIn("permuted blocks", paragraph)
        self.assertIn("randomly varying sizes", paragraph)
        self.assertIn("stratified by site", paragraph)
        self.assertIn("1:1", paragraph)
        self.assertIn("n = 80", paragraph)

    def test_seed_commitment_present(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS))
        self.assertIn("a" * 64, summary["paragraph"])
        self.assertEqual(summary["fields"]["seed_commitment_sha256"], "a" * 64)

    def test_fixed_block_sentence(self):
        parameters = dict(BLOCK_PARAMETERS, block_sizes=[4], strata=[])
        summary = consort_summary(receipt("permuted-block", parameters))
        self.assertIn("permuted blocks of size 4", summary["paragraph"])
        self.assertNotIn("stratified by", summary["paragraph"])

    def test_simple_paragraph(self):
        parameters = {
            "arms": [{"name": "A", "weight": 1}, {"name": "B", "weight": 2}],
            "ratio": "A:1,B:2",
            "n": 60,
        }
        summary = consort_summary(receipt("simple", parameters, total=60))
        self.assertIn("complete (simple) randomization", summary["paragraph"])
        self.assertIn("1:2", summary["paragraph"])
        self.assertIn("60 independent allocations", summary["paragraph"])

    def test_minimization_paragraph(self):
        parameters = {
            "arms": [{"name": "A", "weight": 1}, {"name": "B", "weight": 1}],
            "ratio": "A:1,B:1",
            "factors": ["age_grp", "stage", "site"],
            "metric": "range",
            "p_bias": 0.75,
            "n": 120,
        }
        summary = consort_summary(receipt("minimization", parameters, total=120))
        self.assertIn("Pocock-Simon", summary["paragraph"])
        self.assertIn("age_grp, stage and site", summary["paragraph"])
        self.assertIn("biased-coin probability of 0.75", summary["paragraph"])

    def test_minimization_single_factor(self):
        parameters = {
            "arms": [{"name": "A", "weight": 1}, {"name": "B", "weight": 1}],
            "factors": ["site"],
            "metric": "variance",
            "p_bias": 1.0,
            "n": 10,
        }
        summary = consort_summary(receipt("minimization", parameters, total=10))
        self.assertIn("variance", summary["paragraph"])
        self.assertIn("site", summary["paragraph"])

    def test_placeholders_present(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS))
        self.assertIn("[sequentially numbered", summary["paragraph"])
        self.assertIn("[role]", summary["paragraph"])
        self.assertIn("[location]", summary["paragraph"])

    def test_consort_items(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS))
        self.assertEqual(len(summary["consort_items"]), 4)
        self.assertTrue(any("8a" in item for item in summary["consort_items"]))

    def test_markdown_contains_sections(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS))
        markdown = render_markdown(summary)
        self.assertIn("# Randomization and allocation concealment", markdown)
        self.assertIn("## Audit anchor", markdown)
        self.assertIn("## CONSORT 2010 mapping", markdown)
        self.assertIn("Seed commitment", markdown)

    def test_markdown_deterministic(self):
        first = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS))
        second = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS))
        self.assertEqual(render_markdown(first), render_markdown(second))

    def test_custom_title(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS), title="Trial methods")
        self.assertEqual(summary["title"], "Trial methods")
        self.assertTrue(render_markdown(summary).startswith("# Trial methods"))

    def test_bad_receipt(self):
        with self.assertRaises(ClinicalRandError):
            consort_summary({"engine": "permuted-block"})

    def test_unknown_engine(self):
        with self.assertRaises(ClinicalRandError):
            consort_summary(receipt("magic", {}))

    def test_fields(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS, total=80))
        self.assertEqual(summary["fields"]["arms"], ["Control", "Treatment"])
        self.assertEqual(summary["fields"]["total_allocations"], 80)
        self.assertEqual(summary["fields"]["engine"], "permuted-block")

    def test_notes_include_synthetic(self):
        summary = consort_summary(receipt("permuted-block", BLOCK_PARAMETERS))
        self.assertIn("synthetic_demo_only", summary["notes"])


if __name__ == "__main__":
    unittest.main()
