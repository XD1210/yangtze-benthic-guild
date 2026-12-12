import csv
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures"


class DenominatorTests(unittest.TestCase):
    def test_unknown_individuals_stay_in_the_feeding_denominator(self):
        with TemporaryDirectory() as directory:
            output = Path(directory) / "result.csv"
            subprocess.run([
                sys.executable, str(ROOT / "src" / "diagnose.py"),
                "--samples", str(FIXTURES / "coverage-lt-1-samples.csv"),
                "--traits", str(FIXTURES / "coverage-lt-1-traits.csv"), "--output", str(output),
            ], check=True)
            with output.open(encoding="utf-8-sig", newline="") as file:
                row = next(csv.DictReader(file))
        self.assertEqual(row["classification"], "混合／待判")
        self.assertAlmostEqual(float(row["share_3"]), 0.4)
        self.assertAlmostEqual(float(row["share_U"]), 0.3)

