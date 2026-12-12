"""Measure sensitivity to changing the feeding weights of one taxon at a time."""

import argparse
import csv
import json
import sys
from collections import defaultdict
from importlib import import_module
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
model = import_module("src.diagnose")
MATCH_KEYS = tuple(model.TYPES)
UNSCORED_TRAIT = ({"U": 1}, None, None, False, "")


def load_inputs(args):
    aliases = model.read_aliases(args.aliases)
    traits = model.read_traits(args.traits, aliases)
    rules = json.loads(args.rules.read_text(encoding="utf-8-sig"))
    model.validate_bivalve_rules(rules, traits)
    samples, counts, masses = model.read_observations(args.samples, aliases, args.merge_duplicate_taxa)
    food = {}
    if args.food_evidence:
        for row in model.read_csv(args.food_evidence, (*model.UNIT, "source")):
            key = model.key_for(row)
            if key in food or key not in samples or not row["source"]:
                raise ValueError(f"{key}: 食源证据重复、为空或无匹配站位")
            food[key] = row["source"]
    return traits, rules, counts, masses, food, sorted(samples)


def weight_by_unit(keys, counts, masses):
    count_weights = {key: counts[key] for key in keys}
    mass_weights = {
        key: {taxon: (low + high) / 2 for taxon, (_, low, high) in masses[key].items()}
        for key in keys
    }
    return {"count": count_weights, "mass": mass_weights}


def baseline_labels(modes, traits, rules, food):
    return {
        mode: {
            key: model.assess_feeding(values, traits, rules, food.get(key, "")).label
            for key, values in units.items() if mode == "count" or sum(values.values()) > 0
        }
        for mode, units in modes.items()
    }


def unordered_compound(label):
    suffix = "复合型候选"
    if label.endswith(suffix):
        return "＋".join(sorted(label.removesuffix(suffix).split("＋"))) + suffix
    return label


def analyze(args):
    traits, rules, counts, masses, food, keys = load_inputs(args)
    modes = weight_by_unit(keys, counts, masses)
    baseline = baseline_labels(modes, traits, rules, food)
    by_taxon = defaultdict(list)
    for key, unit_counts in modes["count"].items():
        for taxon in unit_counts:
            by_taxon[taxon].append(key)

    fragile = {mode: defaultdict(set) for mode in modes}
    different_groups = {mode: defaultdict(set) for mode in modes}
    affected = {mode: defaultdict(set) for mode in modes}
    matrix = []
    for taxon, sites in sorted(by_taxon.items()):
        weights, mobility, reworking, bivalve, source = traits.get(taxon, UNSCORED_TRAIT)
        accepted_weights = weights
        if bivalve:
            accepted_weights = rules.get("bivalve_feeding_overrides", {}).get(
                taxon, rules.get("bivalve_feeding_weights") or weights
            )
        baseline_weights = "+".join(f"{key}:{weight:.7g}" for key, weight in accepted_weights.items() if weight)
        for target in MATCH_KEYS:
            new_weight = {target: 1}
            if {k: v for k, v in accepted_weights.items() if v} == new_weight:
                continue
            trial_traits = traits | {taxon: (new_weight, mobility, reworking, bivalve, source)}
            trial_rules = rules
            if bivalve and (taxon in rules.get("bivalve_feeding_overrides", {}) or rules.get("bivalve_feeding_weights")):
                overrides = rules.get("bivalve_feeding_overrides", {}) | {taxon: new_weight}
                trial_rules = rules | {"bivalve_feeding_overrides": overrides}
            flips = {mode: set() for mode in modes}
            changes = {mode: set() for mode in modes}
            for mode, units in modes.items():
                for key in sites:
                    if key not in baseline[mode] or taxon not in units[key]:
                        continue
                    original = baseline[mode][key]
                    trial = model.assess_feeding(units[key], trial_traits, trial_rules, food.get(key, "")).label
                    if trial != original:
                        flips[mode].add(key)
                        fragile[mode][original].add(key)
                        affected[mode][original].add(taxon)
                    if unordered_compound(trial) != unordered_compound(original):
                        changes[mode].add(key)
                        different_groups[mode][original].add(key)
            matrix.append((taxon, baseline_weights, target, len(sites), len(flips["count"]),
                           len(flips["mass"]), len(flips["count"] | flips["mass"]),
                           len(changes["count"]), len(changes["mass"])))

    labels = []
    for mode, unit_labels in baseline.items():
        for label in sorted(set(unit_labels.values())):
            n = sum(value == label for value in unit_labels.values())
            labels.append((mode, label, n, len(fragile[mode][label]), len(affected[mode][label]),
                           len(different_groups[mode][label])))
    return matrix, labels, len(by_taxon)


def write_csv(path, fields, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(fields)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--traits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="路径前缀，追加 -matrix.csv 与 -labels.csv")
    parser.add_argument("--rules", default=model.CONFIG / "rules.json", type=Path)
    parser.add_argument("--aliases", default=model.CONFIG / "aliases.json", type=Path)
    parser.add_argument("--food-evidence", type=Path)
    parser.add_argument("--merge-duplicate-taxa", action="store_true")
    args = parser.parse_args()
    try:
        matrix, labels, taxa = analyze(args)
        if not labels:
            raise ValueError("样方表没有数据")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        write_csv(args.output.with_name(args.output.name + "-matrix.csv"),
                  ("taxon", "baseline_weights", "target_group", "units_with_taxon",
                   "count_units_changed", "mass_units_changed", "either_units_changed",
                   "count_units_changed_ignoring_compound_order", "mass_units_changed_ignoring_compound_order"),
                  matrix)
        write_csv(args.output.with_name(args.output.name + "-labels.csv"),
                  ("weighting", "baseline_label", "units", "susceptible_units", "susceptible_taxa",
                   "susceptible_units_ignoring_compound_order"), labels)
        print(f"{taxa} 类群，{len(matrix)} 个单点扰动")
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
