import csv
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


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


class TaxonomyTests(unittest.TestCase):
    def test_cli_name_resolution_and_family_prior(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            samples, traits = root / "samples.csv", root / "traits.csv"
            result, audit, unresolved = root / "result.csv", root / "audit.csv", root / "unknown.csv"
            samples.write_text(
                "region,batch,station,habitat,sample,area_m2,taxon,count,scientific_name,family\n"
                "R,Y,S,H,A,1,丝异蚓虫,3,,\nR,Y,S,H,A,1,陌生类群,6,Unlisted benthicus,Capitellidae\n"
                "R,Y,S,H,A,1,未知动物,1,,\n", encoding="utf-8")
            traits.write_text(
                "scientific_name,weight_1,weight_2,weight_3,weight_4,weight_5,weight_U\n"
                "Heteromastus filiformis,0,0,1,0,0,0\n", encoding="utf-8")
            command = [sys.executable, str(ROOT / "src/diagnose.py"), "--samples", str(samples), "--traits", str(traits),
                       "--output", str(result), "--guild-audit", str(audit), "--unresolved-output", str(unresolved)]
            subprocess.run(command, check=True, capture_output=True)
            before = rows(result)[0]
            self.assertAlmostEqual(float(before["feeding_classified_coverage"]), .3)
            self.assertEqual(before["unclassified_taxa"], "陌生类群；未知动物")
            self.assertEqual([row["taxon"] for row in rows(unresolved)], ["未知动物"])
            subprocess.run([*command, "--infer-guilds"], check=True, capture_output=True)
            after = rows(result)[0]
            self.assertEqual(after["unclassified_taxa"], "未知动物")
            self.assertEqual(after["inferred_taxon_count"], "1")
            self.assertAlmostEqual(float(after["inferred_individual_share"]), .6)
            self.assertEqual(after["inferred_high_share"], "是")
            by_name = {row["taxon"]: row for row in rows(audit)}
            self.assertEqual(by_name["陌生类群"]["guild_source"], "family_prior")
            self.assertEqual(by_name["丝异蚓虫"]["guild_source"], "measured")
            self.assertTrue(all(before[k] == after[k] for k in before if k.startswith("bpc_")))

    def test_weak_prior_and_explicit_trait(self):
        config = json.loads((ROOT / "config/guild_priors.json").read_text(encoding="utf-8"))
        self.assertTrue(all(v["dispersion"] <= .35 for table in ("genus", "family")
                            for v in config[table].values() if v["use"] == "prior"))
        info = model.Taxon("Unknown nereid", "Annelida", "Polychaeta", "Nereididae")
        traits = {"known": ({"U": 1}, None, None, False, "")}
        sources = {"known": "unknown"}
        model.complete_traits(traits, {"known": model.Taxon("Other nereid")},
                              {"unknown": info, "known": model.Taxon("Other nereid")}, sources, config)
        self.assertNotIn("unknown", traits)
        self.assertEqual(traits["known"][0], {"U": 1})

    def test_bivalve_guard_for_wrong_phylum_or_class(self):
        for info in (model.Taxon("Wrong", "Choanozoa"), model.Taxon("Wrong", "Mollusca", "Gastropoda")):
            with self.subTest(info=info), TemporaryDirectory() as directory:
                path = Path(directory) / "traits.csv"
                path.write_text("taxon,weight_1,weight_2,weight_3,weight_4,weight_5,weight_U,bivalve\n"
                                "河蚬,0,1,0,0,0,0,1\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "河蚬: bivalve=1"):
                    model.read_traits(path, taxonomy={"河蚬": info})
        with redirect_stderr(io.StringIO()) as log:
            model.validate_bivalve_taxonomy("未知名双壳", model.Taxon(""))
        self.assertIn("未知名双壳: bivalve=1 但分类学门纲信息不足", log.getvalue())

