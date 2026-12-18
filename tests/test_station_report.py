import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("station_report", ROOT / "src/station_report.py")
report = importlib.util.module_from_spec(spec)
spec.loader.exec_module(report)


def unit(*values):
    return dict(area_m2=1, **{"share_" + g: v for g, v in zip("12345", values)})


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src))


class StationTest(unittest.TestCase):
    def test_identity_priority(self):
        for name in ("", "Diptera", "Assiminea", "Assiminea sp.", "Assiminea cf. grayana", "A. sp."):
            self.assertEqual(report.priority(name, "reviewed_family")[0], report.CHECK)
        for name in ("Perkinsiana acuminata", "Gammaropsis (Segamphopus) utinomii"):
            self.assertEqual(report.priority(name, "reviewed_family")[0], report.SEARCH)
        self.assertEqual(report.priority("Example taxon", "reviewed_candidate")[0], report.CHECK)

    def test_contributions(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            samples = out / "input.csv"
            samples.write_text("region,batch,station,habitat,sample,area_m2,taxon,count,mass_min_g,mass_max_g\n"
                               "区,年,A,高,1,1,拟沼螺,3,0.2,0.2\n区,年,A,低,2,1,拟沼螺,1,0.1,0.1\n"
                               "区,年,A,低,2,1,尖刺缨虫,1,1,1\n区,年,A,低,2,1,未知类群,5,0.7,0.7\n", "utf8")
            subprocess.run([sys.executable, "-B", ROOT/"src/diagnose.py", "--samples", samples,
                            "--output", out/"details.csv", "--report-dir", out], check=True)
            data = read(out/"index.csv")
            self.assertEqual([float(r["整站鉴定待核占比"]) for r in data[:3]], [.4]*3)
            self.assertEqual(float(data[0]["整站食性待查占比"]), .1)
            ranks = read(out/"contributions.csv")
            self.assertEqual([r["原名"] for r in ranks], ["拟沼螺", "尖刺缨虫", "尖刺缨虫", "拟沼螺"])
            self.assertEqual(float(ranks[0]["占间接推断"]), .8)
            self.assertEqual(ranks[0]["样方分布"], "高/1 3、低/2 1")
            self.assertAlmostEqual(float(ranks[2]["占整站"]), .5)

    def test_scale(self):
        for n in range(1, 6):
            row = unit(*([1/n]*n + [0]*(5-n)))
            self.assertEqual(report.index([row], False, "area")["score"], 25*(n-1))
        self.assertIsNone(report.index([unit(0, 0, 0, 0, 0)], False, "area"))

    def test_complementarity(self):
        split = [unit(1, 0, 0, 0, 0), unit(0, 1, 0, 0, 0)]
        mixed = [unit(.5, .5, 0, 0, 0)] * 2
        a, b = [report.index(rows, False, "equal") for rows in (split, mixed)]
        self.assertEqual(a["score"], b["score"])
        self.assertEqual((a["beta"], b["beta"]), (2, 1))

    def test_permutation(self):
        self.assertEqual(report.paired_p([1]*4), .125)
        self.assertIsNone(report.paired_p([1]*17))
        groups = [dict(zip("12345", [4, 2, 2, 1, 1]))]*12
        tests = report.compare(groups, "12345")
        self.assertEqual(len(tests), 10)
        self.assertLess(tests["1", "2"]["adj"], .05)
        self.assertEqual(tests["2", "3"]["adj"], 1)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            samples = out / "input.csv"
            samples.write_text("region,batch,station,habitat,sample,area_m2,taxon,count\n"
                               "区,年,A,上,1,1,示例刮食类群,9\n区,年,A,下,1,1,示例碎屑类群,1\n"
                               "区,年,B,,1,1,,0\n区,年,C,,1,1,未知类群,1\n", "utf8")
            cmd = [sys.executable, "-B", ROOT/"src/diagnose.py", "--samples", samples,
                   "--traits", ROOT/"examples/traits.csv", "--output", out/"details.csv", "--report-dir", out]
            subprocess.run(cmd, check=True)
            data = read(out/"index.csv")
            self.assertEqual(len(data), 18)
            self.assertEqual(read(out/"contributions.csv"), [])
            self.assertEqual(data[0]["整站鉴定待核占比"], "0.0")
            self.assertFalse(data[3]["整站食性待查占比"])
            self.assertTrue(all(not r["功能完整性指数"] for r in data if r["站位"] != "A" or r["口径"] == "配对质量"))
            self.assertEqual(float(data[0]["功能完整性指数"]), 25)
            self.assertEqual(data[0]["主导类型数"], "2")
            self.assertEqual(data[0]["缺称重个体"], "10")
            self.assertEqual(data[0]["整站合并"], "生产耦合型（植食／刮食）")
            self.assertEqual(read(out/"stations.csv")[0]["samples"], "2")
            self.assertEqual(len(read(out/"details.csv")[0]), 58)
            self.assertNotIn("/*DATA*/", (out/"index.html").read_text("utf8"))

