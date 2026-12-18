import csv
import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from src import diagnose as model

ROOT = Path(__file__).resolve().parents[1]
RULES = json.loads((ROOT / "config" / "rules.json").read_text(encoding="utf-8"))


class DiagnoseTests(unittest.TestCase):
    def test_dominant_threshold_and_omnivore_label(self):
        traits = {
            taxon: ({group: 1}, None, None, False, "")
            for taxon, group in (("杂食类群", "5"), ("碎屑类群", "3"), ("刮食类群", "4"))
        }
        for lead, second, expected in (
            (48, 34, "杂食主导"),
            (45, 35, "杂食主导"),
            (44, 34, "混合／待判"),
            (45, 36, "杂食（论文 O 群）＋沉积／碎屑食复合型候选"),
        ):
            with self.subTest(lead=lead, second=second):
                counts = {"杂食类群": lead, "碎屑类群": second, "刮食类群": 100 - lead - second}
                result = model.diagnose(("示例区", "示例批次", "A", ""), {"1": 1}, counts, {}, traits, RULES, "")
                self.assertEqual(result["classification"], expected)
                self.assertEqual(result["feeding_top"], "杂食（论文 O 群）")
                self.assertEqual(result["share_5"], lead / 100)

    def test_omnivore_column_accepts_legacy_csv(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "traits.csv"
            for column in ("weight_omnivore", "weight_5"):
                with self.subTest(column=column):
                    path.write_text(
                        f"taxon,weight_1,weight_2,weight_3,weight_4,{column},weight_U\n蟹,0,0,0,0,1,0\n",
                        encoding="utf-8",
                    )
                    self.assertEqual(model.read_traits(path)["蟹"][0]["5"], 1)

    def test_partial_bpc_uses_zero_baseline_and_keeps_coverage(self):
        traits = {
            "螺": ({}, (2, 2), (1, 1), False, ""),
            "虫": ({}, (2, 3), (1, 3), False, ""),
        }
        result = model.partial_bpc({"螺": (100, 100, 100), "虫": (4, 1, 4)}, traits, 1, 104)
        self.assertEqual((result["bpc_low"], result["bpc_high"]), (0, 24))
        self.assertEqual((result["bpc_legacy_low"], result["bpc_legacy_high"]), (204, 236))
        self.assertEqual(result["bpc_top_taxa"], "虫")
        self.assertEqual(result["bpc_top_share"], 1)
        self.assertEqual(result["bpc_individual_coverage"], 1)
        self.assertEqual(result["bpc_mass_coverage"], 1)

    def test_rank_and_coverage_statuses(self):
        traits = {"虫": ({}, (2, 2), (2, 2), False, ""), "螺": ({}, (2, 2), (1, 1), False, "")}
        units = [
            ("一", {"虫": (1, 100, 100)}, 10),
            ("一", {"虫": (1, 25, 25)}, 1),
            ("一", {"虫": (1, 1, 1)}, 1),
            ("一", {"螺": (1, 225, 225)}, 1),
            ("一", {}, 1),
            ("二", {"虫": (1, 1, 1)}, 1),
        ]
        rows = [
            {"region": "示例区", "batch": batch, **model.partial_bpc(masses, traits, 1, count)}
            for batch, masses, count in units
        ]
        model.rank_bpc(rows, RULES)
        self.assertEqual(
            [row["bpc_status"] for row in rows],
            ["覆盖不足", "兼具底床再搬运潜力", "名次不足", "已评估贡献为零", "待判", "名次不足"],
        )
        self.assertEqual([row["bpc_rank"] for row in rows], [1, 2, 3, 4, None, 1])
        self.assertEqual([row["bpc_legacy_rank"] for row in rows], [1, 3, 4, 2, None, 1])
        self.assertIsNone(rows[4]["bpc_legacy_low"])
        self.assertIsNone(rows[4]["bpc_legacy_high"])
        self.assertEqual(rows[3]["bpc_top_taxa"], "")

    def test_cli_accepts_bom_and_distinguishes_empty_and_unclassified_units(self):
        with TemporaryDirectory() as directory:
            temp = Path(directory)
            rules = temp / "rules.json"
            rules.write_text(json.dumps(RULES), encoding="utf-8-sig")
            samples = temp / "samples.csv"
            samples.write_text(
                "region,batch,station,habitat,sample,area_m2,taxon,count,mass_min_g,mass_max_g\n"
                "长江口数据2,示例,A,,1,1,,0,,\n"
                "长江口数据2,示例,B,,1,1,缺性状类群,1,,\n"
                "长江口数据2,示例,C,,1,1,黑龙江河篮蛤,3,2,2\n"
                "长江口数据2,示例,C,,1,1,焦河篮蛤,2,,\n",
                encoding="utf-8",
            )
            output = temp / "result.csv"
            traits = temp / "traits.csv"
            traits.write_text(
                "taxon,weight_1,weight_2,weight_3,weight_4,weight_omnivore,weight_U,"
                "mobility_min,mobility_max,reworking_min,reworking_max,bivalve\n"
                "焦河篮蛤,0,1,0,0,0,0,2,2,2,2,1\n"
                "黑龙江河篮蛤,0,0,0,0,1,0,,,,,0\n",
                encoding="utf-8",
            )
            subprocess.run(
                [sys.executable, str(ROOT / "src" / "diagnose.py"), "--samples", str(samples),
                 "--rules", str(rules), "--output", str(output), "--traits", str(traits)],
                check=True,
                capture_output=True,
            )
            with output.open(encoding="utf-8-sig", newline="") as file:
                empty, unclassified, merged = csv.DictReader(file)
            self.assertEqual(empty["classification"], "无采获个体")
            self.assertEqual(empty["feeding_classified_coverage"], "")
            self.assertEqual(unclassified["classification"], "摄食全部未归类")
            self.assertEqual(unclassified["feeding_classified_coverage"], "0.0")
            self.assertEqual(merged["total_count"], "5")
            self.assertEqual(merged["community_top_share"], "1.0")
            self.assertEqual(merged["feeding_classified_coverage"], "1.0")
            self.assertEqual(float(merged["share_2"]), 1)
            subprocess.run([sys.executable, str(ROOT / "src" / "diagnose.py"), "--samples", str(samples),
                            "--rules", str(rules), "--output", str(output), "--traits", str(traits),
                            "--reference-mode", "input"], check=True, capture_output=True)
            with output.open(encoding="utf-8-sig", newline="") as file:
                legacy = list(csv.DictReader(file))[-1]
            self.assertEqual(legacy["share_2"], "0.5")
            self.assertEqual(merged["bpc_top_taxa"], "焦河篮蛤")
            self.assertEqual(merged["bpc_individual_coverage"], "0.6")
            self.assertAlmostEqual(float(merged["bpc_low"]), 2 * 6 ** .5)


if __name__ == "__main__":
    unittest.main()
