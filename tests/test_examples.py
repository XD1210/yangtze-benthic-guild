import csv
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


class ExampleTests(unittest.TestCase):
    def test_cli_example_matches_expected_labels(self):
        with TemporaryDirectory() as directory:
            output = Path(directory) / "result.csv"
            command = [sys.executable, "-X", "utf8", str(ROOT / "src" / "diagnose.py"),
                       "--samples", str(ROOT / "examples" / "samples.csv"),
                       "--traits", str(ROOT / "examples" / "traits.csv"), "--output", str(output)]
            completed = subprocess.run(command, check=True, capture_output=True, encoding="utf-8")
            self.assertEqual(completed.stderr, "")
            with (ROOT / "examples" / "expected.csv").open(encoding="utf-8-sig", newline="") as file:
                expected = list(csv.DictReader(file))
            with output.open(encoding="utf-8-sig", newline="") as file:
                reader = csv.DictReader(file)
                self.assertEqual(len(reader.fieldnames), 58)
                self.assertEqual(reader.fieldnames[43:], [
                    "mass_share_1", "mass_share_2", "mass_share_3", "mass_share_4", "mass_share_5", "mass_share_U",
                    "classification_mass", "weighting_agreement", "bpc_trait_coverage", "bpc_legacy_status",
                    "unclassified_taxa", "name_unresolved", "inferred_taxon_count", "inferred_individual_share",
                    "inferred_high_share",
                ])
                self.assertEqual([{k: row[k] for k in expected[0]} for row in reader], expected)
            normal = output.read_bytes()
            completed = subprocess.run([*command, "--crosswalk", str(Path(directory) / "absent.csv")],
                                       check=True, capture_output=True, encoding="utf-8")
            self.assertEqual(len(completed.stderr.splitlines()), 1)
            self.assertIn("未找到中文名对照库", completed.stderr)
            self.assertEqual(output.read_bytes(), normal)
