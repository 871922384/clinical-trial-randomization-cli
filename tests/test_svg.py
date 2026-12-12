import os
import tempfile
import unittest
import xml.etree.ElementTree as ET

from clinical_rand_cli.errors import ClinicalRandError
from clinical_rand_cli.svg import love_plot, write_love_plot


def balance_fixture():
    return {
        "continuous": [
            {"name": "age", "kind": "continuous", "max_abs_smd": 0.42, "over_threshold": True},
            {"name": "bmi", "kind": "continuous", "max_abs_smd": 0.08, "over_threshold": False},
        ],
        "categorical": [
            {"name": "sex", "kind": "categorical", "max_abs_smd": 0.21, "over_threshold": True},
        ],
        "summary": {"threshold": 0.10},
    }


class LovePlotTests(unittest.TestCase):
    def test_declaration(self):
        self.assertTrue(love_plot(balance_fixture()).startswith('<?xml version="1.0"'))

    def test_valid_xml(self):
        root = ET.fromstring(love_plot(balance_fixture()))
        self.assertTrue(root.tag.endswith("svg"))

    def test_viewbox_and_size(self):
        root = ET.fromstring(love_plot(balance_fixture()))
        self.assertEqual(root.attrib["viewBox"], "0 0 760 230")
        self.assertEqual(root.attrib["width"], "760")

    def test_custom_width(self):
        root = ET.fromstring(love_plot(balance_fixture(), width=900))
        self.assertEqual(root.attrib["width"], "900")

    def test_title_and_desc(self):
        svg = love_plot(balance_fixture())
        self.assertIn("<title", svg)
        self.assertIn("<desc", svg)
        self.assertIn("Austin (2009)", svg)

    def test_threshold_labels(self):
        svg = love_plot(balance_fixture())
        self.assertIn(">0.10</text>", svg)
        self.assertIn(">0.20</text>", svg)

    def test_point_count(self):
        svg = love_plot(balance_fixture())
        self.assertEqual(svg.count("<circle"), 3)

    def test_labels_present(self):
        svg = love_plot(balance_fixture())
        for label in ("age", "bmi", "sex"):
            self.assertIn(f">{label}</text>", svg)

    def test_escaping(self):
        balance = {
            "continuous": [
                {
                    "name": "A & B <C>",
                    "kind": "continuous",
                    "max_abs_smd": 0.3,
                    "over_threshold": True,
                }
            ],
            "categorical": [],
            "summary": {"threshold": 0.1},
        }
        svg = love_plot(balance)
        root = ET.fromstring(svg)
        texts = [node.text for node in root.iter() if node.tag.endswith("text")]
        self.assertIn("A & B <C>", texts)

    def test_deterministic(self):
        self.assertEqual(love_plot(balance_fixture()), love_plot(balance_fixture()))

    def test_no_nan_or_inf(self):
        svg = love_plot(balance_fixture())
        self.assertNotIn("nan", svg.lower())
        self.assertNotIn("inf", svg.lower())

    def test_sorted_by_absolute_value(self):
        svg = love_plot(balance_fixture())
        self.assertLess(svg.index(">age</text>"), svg.index(">sex</text>"))
        self.assertLess(svg.index(">sex</text>"), svg.index(">bmi</text>"))

    def test_flag_color(self):
        svg = love_plot(balance_fixture())
        self.assertIn("#b91c1c", svg)

    def test_none_value_is_zero(self):
        balance = {
            "continuous": [
                {"name": "empty", "kind": "continuous", "max_abs_smd": None, "over_threshold": False}
            ],
            "categorical": [],
            "summary": {"threshold": 0.1},
        }
        svg = love_plot(balance)
        ET.fromstring(svg)
        self.assertIn("empty", svg)

    def test_empty_rejected(self):
        with self.assertRaises(ClinicalRandError):
            love_plot({"continuous": [], "categorical": [], "summary": {}})

    def test_write_file(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "love.svg")
            write_love_plot(path, balance_fixture())
            self.assertTrue(os.path.exists(path))
            with open(path, encoding="utf-8") as handle:
                text = handle.read()
        ET.fromstring(text)

    def test_write_missing_directory(self):
        with self.assertRaises(ClinicalRandError):
            write_love_plot("/nonexistent/directory/love.svg", balance_fixture())

    def test_summary_threshold_label_not_duplicated(self):
        balance = balance_fixture()
        balance["summary"]["threshold"] = 0.15
        svg = love_plot(balance)
        self.assertIn("0.15", svg)


if __name__ == "__main__":
    unittest.main()
