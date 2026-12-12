import io
import json
import subprocess
import sys
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from tempfile import TemporaryDirectory

from src import diagnose as model

ROOT = Path(__file__).resolve().parents[1]
RULES = json.loads((ROOT / "config" / "rules.json").read_text(encoding="utf-8"))
UNIT = ("海区", "批次", "站位", "高")
SAMPLE_FIELDS = "region,batch,station,habitat,sample,area_m2,taxon,count,mass_min_g,mass_max_g\n"


class WeightingTests(unittest.TestCase):
    def test_biomass_assessment_has_its_own_denominator_and_label(self):
        traits = {"螺": ({"4": 1}, None, None, False, ""), "蛤": ({"2": 1}, None, None, False, "")}
        counts = {"螺": 9, "蛤": 1, "未知": 1}
        masses = {"螺": (9, 0, 2), "蛤": (1, 18, 20), "未知": (1, 1, 1)}
        row = model.diagnose(UNIT, {"1": 1}, counts, masses, traits, RULES, "")
        self.assertEqual(row["classification"], "生产耦合型（植食／刮食）")
        self.assertEqual(row["classification_mass"], "悬浮颗粒转移型")
        self.assertEqual(row["weighting_agreement"], "不一致")
        self.assertEqual(row["mass_share_2"], 19 / 21)
        self.assertEqual(row["mass_share_U"], 1 / 21)
        empty_mass = model.diagnose(UNIT, {"1": 1}, counts, {}, traits, RULES, "")
        self.assertTrue(all(empty_mass[f"mass_share_{group}"] is None for group in model.GROUPS))
        self.assertIsNone(empty_mass["classification_mass"])
        self.assertEqual(empty_mass["weighting_agreement"], "不可算")
        pending = "混合／待判"
        dominant = "悬浮颗粒转移型"
        for count_label, mass_label, expected in (
            (dominant, dominant, "一致"), (dominant, pending, "仅个体数"),
            (pending, dominant, "仅质量"), (pending, "摄食全部未归类", "两者皆待判"),
        ):
            with self.subTest(count_label=count_label, mass_label=mass_label):
                self.assertEqual(model.compare_feeding(count_label, mass_label), expected)

    def test_bivalve_overrides_apply_to_counts_and_mass_and_are_validated(self):
        traits = {name: ({"2": 1}, None, None, True, "") for name in ("蛤", "蚶")}
        counts = {"蛤": 3, "蚶": 2}
        masses = {"蛤": (3, 8, 8), "蚶": (2, 2, 2)}
        rules = {**RULES, "bivalve_feeding_overrides": {"蛤": {"2": 1}, "缺失": {"1": 0, "3": 1}}}
        with redirect_stderr(io.StringIO()) as log:
            model.validate_bivalve_rules(rules, traits)
        self.assertIn("缺失 未在性状表中找到", log.getvalue())
        row = model.diagnose(UNIT, {"1": 1}, counts, masses, traits, rules, "")
        self.assertEqual((row["share_2"], row["share_4"]), (4 / 5, 1 / 5))
        self.assertEqual((row["mass_share_2"], row["mass_share_4"]), (.9, .1))
        for weights in ({"2": .9}, {"U": 1}, {"2": 2, "3": -1}, {"2": "1"}):
            with self.subTest(weights=weights), self.assertRaisesRegex(ValueError, "bivalve_feeding_overrides/蛤"):
                model.validate_bivalve_rules({**RULES, "bivalve_feeding_overrides": {"蛤": weights}}, traits)

    def test_bpc_trait_coverage_counts_taxa_with_and_without_mass(self):
        traits = {
            "虫": ({"3": 1}, (2, 2), (2, 2), False, ""),
            "螺": ({"4": 1}, (2, 2), (1, 1), False, ""),
        }
        row = model.diagnose(UNIT, {"1": 1}, {"虫": 9, "螺": 1, "未知": 20},
                             {"虫": (9, 2, 2)}, traits, RULES, "")
        self.assertEqual(row["bpc_trait_coverage"], 2 / 3)
        self.assertEqual(row["bpc_individual_coverage"], 9 / 30)
        self.assertEqual(row["bpc_mass_coverage"], 1)
        model.rank_bpc([row], {**RULES, "bpc_min_units": 1})
        self.assertEqual(row["bpc_status"], "覆盖不足")

    def test_same_raw_taxon_merges_only_when_enabled_and_requires_all_masses(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "samples.csv"
            for mass in ("0.1,0.2", ","):
                with self.subTest(mass=mass):
                    path.write_text(
                        SAMPLE_FIELDS + "海区,批次,站位,高,1,1,蛤,8,6.44,6.44\n"
                        f"海区,批次,站位,高,1,1,蛤,4,{mass}\n", encoding="utf-8",
                    )
                    with self.assertRaisesRegex(ValueError, "样方内类群重复"):
                        model.read_observations(path)
                    with redirect_stderr(io.StringIO()) as log:
                        samples, counts, masses = model.read_observations(path, merge_duplicate_taxa=True)
                    self.assertEqual(samples[UNIT], {"1": 1})
                    self.assertEqual(counts[UNIT], {"蛤": 12})
                    if mass == ",":
                        self.assertEqual(masses[UNIT], {})
                    else:
                        paired, lower, upper = masses[UNIT]["蛤"]
                        self.assertEqual(paired, 12)
                        self.assertAlmostEqual(lower, 6.54)
                        self.assertAlmostEqual(upper, 6.64)
                    self.assertIn("合并重复类群 1 处", log.getvalue())

    def test_alias_configuration_replaces_defaults_and_reports_merges(self):
        with TemporaryDirectory() as directory:
            temp = Path(directory)
            aliases = temp / "aliases.json"
            aliases.write_text('{"旧螺": "现用螺"}', encoding="utf-8-sig")
            samples = temp / "samples.csv"
            samples.write_text(SAMPLE_FIELDS + "海区,批次,站位,高,1,1,旧螺,1,,\n", encoding="utf-8")
            output = temp / "result.csv"
            command = [sys.executable, "-X", "utf8", str(ROOT / "src" / "diagnose.py"),
                       "--samples", str(samples), "--traits", str(ROOT / "examples" / "traits.csv"),
                       "--output", str(output), "--aliases"]
            run = subprocess.run(command + [str(aliases)], check=True, capture_output=True, encoding="utf-8")
            self.assertIn("别名合并 1 条：旧螺 → 现用螺", run.stderr)
            self.assertIn("现用螺", output.read_text(encoding="utf-8-sig"))
            missing = subprocess.run(command + [str(temp / "missing.json")], check=False, capture_output=True,
                                     encoding="utf-8")
            self.assertEqual(missing.returncode, 2)
            self.assertIn("missing.json", missing.stderr)

    def test_legacy_status_uses_legacy_rank_and_same_status_thresholds(self):
        traits = {"虫": ({}, (2, 2), (2, 2), False, ""), "螺": ({}, (2, 2), (1, 1), False, "")}
        rows = [{"region": "海区", "batch": "批次", **model.partial_bpc(masses, traits, 1, n)}
                for masses, n in (({"虫": (1, 9, 9)}, 1), ({"螺": (1, 99, 99)}, 1), ({}, 1),
                                   ({"虫": (1, 1, 1)}, 1))]
        model.rank_bpc(rows, RULES)
        self.assertEqual(rows[1]["bpc_status"], "已评估贡献为零")
        self.assertEqual(rows[1]["bpc_legacy_status"], "兼具底床再搬运潜力")
        self.assertEqual(rows[0]["bpc_legacy_status"], "名次不足")
        self.assertEqual(rows[2]["bpc_legacy_status"], "待判")


if __name__ == "__main__":
    unittest.main()

