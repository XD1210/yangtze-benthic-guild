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


    def test_species_library(self):
        names = model.read_taxonomy(ROOT/"data/taxonomy_snapshot.csv", ROOT/"data/vernacular_crosswalk.csv")
        diets = model.read_diets(ROOT/"config/diet_library.json", names)
        obs = {t: model.input_taxon({"taxon": t}, names)[1] for t in
               ("红狼牙虾虎鱼", "竿矛尾虾虎鱼", "鲢", "虾虎鱼", "其他虾虎鱼", "Odontamblyopus rubicundus")}
        obs["不熟悉的名称"] = model.input_taxon({"taxon": "不熟悉的名称",
                                             "scientific_name": "Luciogobius guttatus"}, names)[1]
        traits = {"红狼牙虾虎鱼": ({"U": 1}, (1, 2), (3, 4), False, "")}
        sources = {"红狼牙虾虎鱼": "unknown"}
        model.complete_traits(traits, {"红狼牙虾虎鱼": obs["红狼牙虾虎鱼"]}, obs, sources, {}, diets)
        for t in ("红狼牙虾虎鱼", "竿矛尾虾虎鱼", "不熟悉的名称", "Odontamblyopus rubicundus"):
            self.assertEqual(traits[t][0], {"1": 1})
            self.assertEqual(sources[t], "species_evidence")
        self.assertEqual(traits["红狼牙虾虎鱼"][1], (1, 2))
        self.assertEqual(traits["鲢"][0], {"2": 1})
        self.assertEqual(sources["虾虎鱼"], "unknown")
        self.assertNotIn("其他虾虎鱼", traits)

    def test_diet_priority_and_conflict(self):
        names = {}
        diets = model.read_diets(ROOT/"config/diet_library.json", names)
        info = {"鲢": names["鲢"]}
        traits = {"鲢": ({"5": .6, "U": .4}, None, None, False, "")}
        model.complete_traits(traits, info, info.copy(), {"鲢": "measured"}, {}, diets)
        self.assertEqual(traits["鲢"][0]["5"], .6)
        with self.assertRaises(ValueError):
            model.input_taxon({"taxon": "鲢", "family": "Gobiidae"}, names)

    def test_reviewed_reference_is_optional(self):
        with TemporaryDirectory() as directory:
            out = Path(directory)
            (out/"input.csv").write_text("region,batch,station,habitat,sample,area_m2,taxon,count,family\n"
                                          "R,B,S,H,1,1,Example taxon,2,Fam\n", "utf8")
            (out/"traits.csv").write_text("taxon,weight_1,weight_2,weight_3,weight_4,weight_5,weight_U,摄食原库参考编号\n"
                                           "Example taxon,0,0,0,0,0,1,123\n", "utf8")
            ref = {"Example taxon": {"family": "Fam", "rank": "科", "group": "2", "url": "https://example.org"}}
            (out/"ref.json").write_text(json.dumps(ref), "utf8")
            cmd = [sys.executable, ROOT/"src/diagnose.py", "--samples", out/"input.csv", "--traits", out/"traits.csv",
                   "--output", out/"out.csv", "--report-dir", out, "--references", out/"ref.json"]
            subprocess.run(cmd, check=True)
            self.assertEqual(rows(out/"evidence.csv")[0]["依据"], "unknown")
            subprocess.run(cmd + ["--use-reviewed"], check=True)
            after = rows(out/"evidence.csv")[0]
            self.assertEqual(after["原库参考编号"], "123")
            self.assertEqual(after["依据"], "reviewed_family")
            self.assertEqual(float(rows(out/"out.csv")[0]["share_2"]), 1.)
            self.assertEqual(rows(out/"out.csv")[0]["inferred_taxon_count"], "1")

    def test_catalogue_modes(self):
        refs = json.loads((ROOT/"config/feeding_references.json").read_text("utf8"))
        rules = json.loads((ROOT/"config/rules.json").read_text("utf8"))
        obs = {"a": model.Taxon("Helice tientsinensis", family="Varunidae"),
               "b": model.Taxon("Unknown species", family="Sabellidae"),
               "c": model.Taxon("Other species", taxon_class="Gastropoda"),
               "d": model.Taxon("Assiminea lutea", family="Assimineidae"),
               "e": model.Taxon("Nephtys glabra", family="Nephtyidae")}
        for mode in ("literature", "species", "input"):
            traits = {"a": ({"1": 1}, None, None, False, ""), "d": ({"3": 1}, None, None, False, "")}
            traits["e"] = traits["d"]
            sources = {"a": "assumed", "b": "unknown", "c": "unknown", "d": "measured", "e": "measured"}
            model.apply_references(refs, obs, traits, sources, rules, mode, {})
            self.assertEqual(traits["a"][0], {"1": 1} if mode == "input" else {"5": 1})
            self.assertEqual("b" in traits, mode == "literature")
            self.assertNotIn("c", traits)
            self.assertEqual(traits["d"][0], {"3": 1})
            self.assertEqual(traits["e"][0], {"3": 1} if mode == "input" else {"1": 1})

    def test_assiminea_rank_and_scenarios(self):
        refs = json.loads((ROOT/"config/feeding_references.json").read_text("utf8"))
        obs = {k: model.Taxon(v, family="Assimineidae") for k, v in
               [("属记录", "Assiminea"), ("已核名", "Assiminea grayana")]}
        for mode in ("literature", "species", "input"):
            rules = json.loads((ROOT/"config/rules.json").read_text("utf8"))
            traits = {}
            sources = dict.fromkeys(obs, "unknown")
            model.apply_references(refs, obs, traits, sources, rules, mode, {})
            scenarios = rules["feeding_scenarios"]
            self.assertEqual("属记录" in traits, mode == "literature")
            self.assertEqual("已核名" in traits, mode != "input")
            self.assertEqual("拟沼螺属级记录按植食" in scenarios, mode == "literature")
            self.assertEqual("堇拟沼螺按悬浮食" in scenarios, mode != "input")
            if mode == "literature":
                self.assertEqual(sources["属记录"], model.RANK_SOURCE["属"])
                self.assertEqual(traits["属记录"][0], {"3": 0.5, "4": 0.5})
                self.assertEqual(scenarios["拟沼螺属级记录按植食"], {"属记录": {"4": 1}})
            if mode != "input":
                self.assertEqual(sources["已核名"], model.RANK_SOURCE["种"])
                self.assertEqual(scenarios["堇拟沼螺按悬浮食"], {"已核名": {"2": 1}})

    def test_reference_values(self):
        refs = json.loads((ROOT/"config/feeding_references.json").read_text("utf8"))
        profiles = refs.pop("_fallbacks")
        for ref in list(refs.values()) + [v for table in profiles.values() for v in table.values()]:
            self.assertTrue(ref["url"].startswith("https://"))
            self.assertIn(ref["rank"], model.RANK_SOURCE)
            if "weights" in ref:
                self.assertAlmostEqual(sum(ref["weights"].values()), 1)
                self.assertTrue(ref["weights"].keys() <= model.TYPES.keys())
