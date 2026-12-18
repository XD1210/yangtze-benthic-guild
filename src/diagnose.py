"""Apply the Yangtze intertidal benthic guild and partial BPc rules."""

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from math import ceil, isclose, isfinite, log, sqrt
from pathlib import Path
from typing import NamedTuple

GROUPS = {
    "1": "捕食／食腐",
    "2": "悬浮食",
    "3": "沉积／碎屑食",
    "4": "植食／刮食",
    "5": "杂食（论文 O 群）",
    "U": "未归类",
}
TYPES = {
    "1": "捕食／食腐主导",
    "2": "悬浮颗粒转移型",
    "3": "碎屑利用型",
    "4": "生产耦合型（植食／刮食）",
    "5": "杂食主导",
}
UNIT = ("region", "batch", "station", "habitat")
WEIGHTS = {code: "weight_" + code for code in GROUPS}
WEIGHTS["5"] = "weight_omnivore"
CONFIG = Path(__file__).resolve().parents[1] / "config"
DATA = CONFIG.parent / "data"
VERSION = "0.4.6"
PENDING_FEEDING = {"混合／待判", "无采获个体", "摄食全部未归类"}


class FeedingAssessment(NamedTuple):
    groups: dict
    totals: dict
    order: list
    first: list
    coverage: float | None
    changes: list
    bivalve_shares: dict
    label: str


def read_aliases(path):
    aliases = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(aliases, dict) or any(
        not alias or alias != alias.strip()
        or not isinstance(name, str) or not name or name != name.strip()
        for alias, name in aliases.items()
    ):
        raise ValueError(f"{path}: 别名配置须为原始名到现用名的对象，名称须为非空字符串")
    resolved = {}
    for alias, name in aliases.items():
        seen = {alias}
        while name in aliases:
            if name in seen:
                raise ValueError(f"{path}: 类群别名形成循环：{alias}")
            seen.add(name)
            name = aliases[name]
        resolved[alias] = name
    return resolved


def read_csv(path, required, aliases=None):
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)
        columns = set(reader.fieldnames or ())
        renames = {}
        for current, legacy in (aliases or {}).items():
            if legacy in columns:
                if current in columns:
                    raise ValueError(f"{path}: {current} 和 {legacy} 只能填写一列")
                renames[legacy] = current
        missing = set(required) - {renames.get(key, key) for key in columns}
        if missing:
            raise ValueError(f"{path}: 缺少字段 {', '.join(sorted(missing))}")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: 字段数错误")
            yield {renames.get(key, key): value.strip() for key, value in row.items()}


def number(value, field):
    x = float(value)
    if not isfinite(x) or x < 0:
        raise ValueError(f"{field} 需要有限的非负数，收到 {value!r}")
    return x


def bounds(row, first, second):
    a, b = row.get(first, ""), row.get(second, "")
    if not a and not b:
        return None
    if not a or not b:
        raise ValueError(f"{first} 和 {second} 须同时填写")
    lo, hi = number(a, first), number(b, second)
    if lo > hi:
        raise ValueError(f"{first} 不能大于 {second}")
    return lo, hi


class Taxon(NamedTuple):
    scientific_name: str
    phylum: str = ""
    taxon_class: str = ""
    family: str = ""
    genus: str = ""


def read_taxonomy(path, crosswalk=None, taxon_aliases=None):
    names = {}
    for row in read_csv(path, ("taxon", "latin", "matched", "phylum", "class", "family", "genus")):
        if row["matched"] and row["phylum"]:
            taxon = Taxon(row["matched"], row["phylum"], row["class"], row["family"], row["genus"])
            for key in (row["taxon"], row["latin"], row["matched"]):
                if key:
                    names[key] = taxon
    crosswalk_rows = ()
    if crosswalk is not None and Path(crosswalk).exists():
        crosswalk_rows = read_csv(Path(crosswalk), ("chinese_name", "latin_name", "accepted_name", "match_status",
                                                   "phylum_latin", "class_latin", "family_latin"))
    else:
        location = f"（{crosswalk}）" if crosswalk is not None else ""
        print(f"警告：未找到中文名对照库{location}，仅使用分类学快照解析名称", file=sys.stderr)
    for row in crosswalk_rows:
        chinese = row["chinese_name"]
        if row["match_status"] not in {"confirmed", "higher_rank"} or not row["accepted_name"]:
            continue
        scientific = row["accepted_name"]
        genus = scientific.split()[0] if row.get("rank") in {"种", "种（推定）", "亚种", "属"} else ""
        taxon = Taxon(scientific, row["phylum_latin"], row["class_latin"], row["family_latin"], genus)
        names[chinese] = taxon
        names[scientific] = taxon
        if row["latin_name"]:
            names[row["latin_name"]] = taxon
    # Supply missing labels in both directions, keeping existing taxonomy for each spelling.
    aliases = taxon_aliases or {}
    for alias, canonical in aliases.items():
        if alias in names:
            names.setdefault(canonical, names[alias])
    for alias, canonical in aliases.items():
        if canonical in names:
            names.setdefault(alias, names[canonical])
    return names


def input_taxon(row, names):
    if "taxon" not in row and "scientific_name" not in row:
        raise ValueError("缺少 taxon 或 scientific_name 列")
    explicit = row.get("scientific_name", "")
    label = row.get("taxon") or explicit
    scientific = explicit or label
    known = names.get(scientific)
    if known is None:
        latin = scientific if scientific and scientific.isascii() and scientific[0].isupper() else ""
        genus = latin.split()[0] if len(latin.split()) > 1 else ""
        known = Taxon(latin, genus=genus)
    recorded = names.get(label)
    if explicit and recorded and recorded.scientific_name != known.scientific_name:
        raise ValueError(f"{label}: scientific_name 与对照库冲突 ({explicit})")
    for field, declared, recorded in (
        ("phylum", row.get("phylum"), known.phylum),
        ("class", row.get("class"), known.taxon_class),
        ("family", row.get("family"), known.family),
        ("genus", row.get("genus"), known.genus),
    ):
        if declared and recorded and declared.casefold() != recorded.casefold():
            raise ValueError(f"{label}: {field} 与对照库冲突 ({declared} / {recorded})")
    return label, Taxon(known.scientific_name, known.phylum or row.get("phylum", ""),
                        known.taxon_class or row.get("class", ""), known.family or row.get("family", ""),
                        known.genus or row.get("genus", ""))


def validate_bivalve_taxonomy(label, taxon, fallback=None, *, warn_missing=True):
    fallback = fallback if fallback is not None else taxon
    phylum = taxon.phylum or fallback.phylum
    taxon_class = taxon.taxon_class or fallback.taxon_class
    if ((phylum and phylum.casefold() != "mollusca")
            or (taxon_class and taxon_class.casefold() != "bivalvia")):
        raise ValueError(f"{label}: bivalve=1 与 {phylum}/{taxon_class} 冲突")
    if warn_missing and not (phylum and taxon_class):
        print(f"警告：{label}: bivalve=1 但分类学门纲信息不足，无法完成门纲校验", file=sys.stderr)


def read_traits(path, taxon_aliases=None, taxonomy=None, metadata=None, sources=None):
    out = {}
    for row in read_csv(path, WEIGHTS.values(), {"weight_omnivore": "weight_5"}):
        taxon, resolved = input_taxon(row, taxonomy or {})
        if not taxon or taxon in out:
            raise ValueError(f"性状表类群为空或重复：{taxon!r}")
        weights = {code: number(row[column] or "0", column) for code, column in WEIGHTS.items()}
        total = sum(weights.values())
        if not isclose(total, 1, abs_tol=.001):
            raise ValueError(f"{taxon} 的摄食权重之和须为 1")
        mobility = bounds(row, "mobility_min", "mobility_max")
        reworking = bounds(row, "reworking_min", "reworking_max")
        if (mobility is None) != (reworking is None):
            raise ValueError(f"{taxon} 的活动性与再搬运评分须同时存在")
        if mobility and (mobility[0] < 1 or mobility[1] > 4 or reworking[0] < 1 or reworking[1] > 5):
            raise ValueError(f"{taxon} 的 M/R 超出 1–4 / 1–5")
        bivalve = row.get("bivalve", "").lower()
        if bivalve not in {"", "0", "1", "false", "true"}:
            raise ValueError(f"{taxon} 的 bivalve 须为 0 或 1")
        if bivalve in {"1", "true"}:
            validate_bivalve_taxonomy(taxon, resolved, warn_missing=False)
        if metadata is not None:
            metadata[taxon] = resolved
        if sources is not None:
            source = row.get("guild_source") or ("unknown" if weights["U"] == total else "measured")
            if source not in {"unknown", "measured", "assumed"}:
                raise ValueError(f"{taxon}: 输入性状 guild_source 须为 measured、assumed 或 unknown")
            sources[taxon] = source
        out[taxon] = (
            {code: weight / total for code, weight in weights.items()},
            mobility, reworking, bivalve in {"1", "true"},
            row.get("algal_feeding_source", ""),
        )
    for alias, taxon in (taxon_aliases or {}).items():
        if alias in out:
            alias_trait = out.pop(alias)
            if taxon in out and out[taxon][0] != alias_trait[0]:
                print(f"警告：{alias} 与 {taxon} 的摄食权重不同，采用 {taxon} 的性状", file=sys.stderr)
            out.setdefault(taxon, alias_trait)
            for mapping in (metadata, sources):
                if mapping is not None:
                    mapping.setdefault(taxon, mapping.pop(alias))
    return out


def key_for(row):
    key = tuple(row[name] for name in UNIT)
    if not all(key[:3]):
        raise ValueError("region、batch、station 须填写")
    return key


def read_observations(path, taxon_aliases=None, merge_duplicate_taxa=False, taxonomy=None, metadata=None, points=None):
    samples, counts, masses = defaultdict(dict), defaultdict(Counter), defaultdict(dict)
    taxon_aliases = taxon_aliases or {}
    records = {}
    duplicates = set()
    renamed = Counter()
    for row in read_csv(path, (*UNIT, "sample", "area_m2", "count")):
        key = key_for(row)
        sample = row["sample"]
        source_taxon, resolved = input_taxon(row, taxonomy or {})
        taxon = taxon_aliases.get(source_taxon, source_taxon)
        area = number(row["area_m2"], "area_m2")
        n = number(row["count"], "count")
        mass = bounds(row, "mass_min_g", "mass_max_g")
        if not sample or area == 0 or not n.is_integer() or (n and not taxon):
            raise ValueError(f"{key}/{sample}: 需填写样方、正面积、整数计数和正计数类群")
        if mass and not n:
            raise ValueError(f"{key}/{sample}/{taxon}: 无个体数的称重无法配对")
        n = int(n)
        if n and metadata is not None:
            if taxon != source_taxon and not row.get("scientific_name"):
                _, resolved = input_taxon({"taxon": taxon}, taxonomy or {})
            previous_name = metadata.setdefault(taxon, resolved)
            if any(a and b and a.casefold() != b.casefold() for a, b in zip(resolved, previous_name)):
                raise ValueError(f"{taxon}: 样方记录的学名或分类信息冲突")
            metadata[taxon] = Taxon(*(a or b for a, b in zip(previous_name, resolved)))
        record_key = (key, sample, source_taxon)
        if record_key in records and not merge_duplicate_taxa:
            raise ValueError(f"{key}/{sample}/{source_taxon}: 样方内类群重复")
        previous = samples[key].setdefault(sample, area)
        if not isclose(previous, area):
            raise ValueError(f"{key}/{sample}: 同一样方面积冲突")
        if taxon != source_taxon:
            renamed[source_taxon, taxon] += 1
        if mass and mass[1] == 0:
            mass = None
        if record_key in records:
            duplicates.add(record_key)
            old_n, old_mass = records[record_key]
            n += old_n
            mass = (old_mass[0] + mass[0], old_mass[1] + mass[1]) if old_mass and mass else None
        records[record_key] = (n, mass)
    for (key, sample, source_taxon), (n, mass) in records.items():
        taxon = taxon_aliases.get(source_taxon, source_taxon)
        if points is not None:
            point_counts, point_mass, pairs = points.setdefault((*key, sample), (Counter(), Counter(), {}))
            if n:
                point_counts[taxon] += n
            if mass:
                point_mass[taxon] += sum(mass) / 2
                old = pairs.get(taxon, (0, 0., 0.))
                pairs[taxon] = (old[0] + n, old[1] + mass[0], old[2] + mass[1])
        if n:
            counts[key][taxon] += n
        if mass:
            old = masses[key].get(taxon, (0, 0., 0.))
            masses[key][taxon] = (old[0] + n, old[1] + mass[0], old[2] + mass[1])
    if duplicates:
        key, sample, taxon = min(duplicates)
        example = "/".join((*key, sample, taxon))
        print(f"合并重复类群 {len(duplicates)} 处（样例：{example}）", file=sys.stderr)
    for (alias, taxon), n in sorted(renamed.items()):
        print(f"别名合并 {n} 条：{alias} → {taxon}", file=sys.stderr)
    return samples, counts, masses


def read_diets(path, taxonomy):
    """Join verified names to dietary evidence without inferring diet from a name fragment."""
    config = json.loads(path.read_text(encoding="utf-8-sig"))
    diets = {}
    for scientific, record in config["species"].items():
        code = config["modes"][record["mode"]]
        key = scientific.casefold()
        if (len(scientific.split()) != 2 or key in diets or code not in TYPES
                or not all(record[k].strip() for k in ("source", "phylum", "class", "family"))):
            raise ValueError(f"{scientific}: 食性库学名、分类、来源或组别无效")
        info = Taxon(scientific, record["phylum"], record["class"], record["family"], scientific.split()[0])
        for name in [scientific, *record["names"]]:
            known = taxonomy.setdefault(name, info)
            if any(a and a.casefold() != b.casefold() for a, b in zip(known, info)):
                raise ValueError(f"{name}: 食性库与分类库冲突，请核实分类或关闭食性库")
            taxonomy[name] = info
        diets[key] = (info, code, record)
    return diets


def complete_traits(traits, trait_names, observations, sources, prior_config, diets=None):
    by_name = defaultdict(list)
    for taxon, info in trait_names.items():
        if info.scientific_name:
            by_name[info.scientific_name.casefold()].append(taxon)
    for taxon, info in observations.items():
        if taxon in traits:
            declared = trait_names[taxon]
            if any(a and b and a.casefold() != b.casefold() for a, b in zip(declared, info)):
                raise ValueError(f"{taxon}: 样方学名或分类与性状冲突")
            info = Taxon(*(a or b for a, b in zip(info, declared)))
            observations[taxon] = info
        else:
            matches = by_name.get(info.scientific_name.casefold(), [])
            if len(matches) > 1:
                raise ValueError(f"{taxon}: 学名对应多条性状：{', '.join(matches)}")
            if matches:
                traits[taxon] = traits[matches[0]]
                sources[taxon] = sources[matches[0]]
            else:
                sources[taxon] = "unknown"
        current = traits.get(taxon)
        if current:
            if current[3]:
                validate_bivalve_taxonomy(taxon, info)
                continue
            if current[0].get("U") != 1 or sources[taxon] != "unknown":
                continue
        diet = (diets or {}).get(info.scientific_name.casefold())
        if diet:
            reference, code, _ = diet
            if any(a and a.casefold() != b.casefold() for a, b in zip(info, reference)):
                raise ValueError(f"{taxon}: 分类地位与食性证据冲突")
            observations[taxon] = reference
            traits[taxon] = ({code: 1.0}, *(current[1:] if current else (None, None, False, "")))
            sources[taxon] = "species_evidence"
            continue
        if current:
            continue
        for rank, name in (("genus", info.genus), ("family", info.family)):
            prior = prior_config.get(rank, {}).get(name, {})
            if prior.get("use") != "prior" or prior.get("n", 0) < 2 or prior.get("dispersion", 1) > .35:
                continue
            weights = prior["weights"]
            if (not set(weights) <= TYPES.keys() or any(type(v) not in {int, float} or not 0 <= v <= 1
                                                       for v in weights.values())):
                raise ValueError(f"{rank}/{name}: 先验摄食权重无效")
            total = sum(weights.values())
            if not isclose(total, 1, abs_tol=.002):
                raise ValueError(f"{rank}/{name}: 先验摄食权重之和须为 1")
            # Feeding priors carry no M/R score or food-source evidence.
            traits[taxon] = ({k: v / total for k, v in weights.items()}, None, None, False, "")
            sources[taxon] = rank + "_prior"
            break


def group_counts(counts, traits, bivalve_weights=None, overrides=None, bivalve_overrides=None):
    groups = {code: Counter() for code in GROUPS}
    bivalve_overrides = bivalve_overrides or {}
    for taxon, n in counts.items():
        trait = traits.get(taxon)
        weight = trait[0] if trait else {"U": 1}
        if trait and trait[3]:
            weight = bivalve_overrides.get(taxon, bivalve_weights or weight)
        if overrides and taxon in overrides:
            weight = overrides[taxon]
        for code, fraction in weight.items():
            if fraction:
                groups[code][taxon] += n * fraction
    return groups


def leaders(total):
    order = sorted("12345", key=total.get, reverse=True)
    first = total[order[0]]
    return order, [group for group in order if isclose(total[group], first, abs_tol=1e-9) and first > 0]


def top(values):
    largest = max(values.values(), default=0)
    return "／".join(sorted(k for k, v in values.items() if v == largest and largest > 0)), largest


def partial_bpc(masses, traits, area, n):
    low, high, count, mass = 0., 0., 0, 0.
    legacy_low, legacy_high = 0., 0.
    contributions = {}
    paired_mass = sum((lo + hi) / 2 for _, lo, hi in masses.values())
    for taxon, (paired_count, lo, hi) in masses.items():
        trait = traits.get(taxon)
        if not trait or trait[1] is None:
            continue
        ml, mh = trait[1]
        rl, rh = trait[2]
        lower_base = sqrt(paired_count * lo) / area * ml
        upper_base = sqrt(paired_count * hi) / area * mh
        lower = lower_base * (rl - 1)
        upper = upper_base * (rh - 1)
        low += lower
        high += upper
        legacy_low += lower_base * rl
        legacy_high += upper_base * rh
        count += paired_count
        mass += (lo + hi) / 2
        contributions[taxon] = (lower + upper) / 2
    name, value = top(contributions)
    midpoint = (low + high) / 2
    return {
        "bpc_low": low if count else None, "bpc_high": high if count else None,
        "bpc_individual_coverage": count / n if n else None,
        "bpc_mass_coverage": mass / paired_mass if paired_mass else None,
        "bpc_top_taxa": name, "bpc_top_share": value / midpoint if midpoint else None,
        "bpc_rank": None, "bpc_rank_n": None, "bpc_status": "待判",
        "bpc_legacy_low": legacy_low if count else None,
        "bpc_legacy_high": legacy_high if count else None,
        "bpc_legacy_rank": None,
    }


def assess_feeding(amounts, traits, rules, food_source):
    n = sum(amounts.values())
    bivalve_weights = rules.get("bivalve_feeding_weights")
    bivalve_overrides = rules.get("bivalve_feeding_overrides", {})
    groups = group_counts(amounts, traits, bivalve_weights, bivalve_overrides=bivalve_overrides)
    totals = {code: sum(items.values()) for code, items in groups.items()}
    order, first = leaders(totals)
    a, b = order[:2]
    lead, second = (totals[a] / n, totals[b] / n) if n else (0, 0)
    gap = lead - second
    coverage = 1 - totals["U"] / n if n else None
    changes = []
    for name, overrides in rules["feeding_scenarios"].items():
        alternative = group_counts(amounts, traits, bivalve_weights, overrides, bivalve_overrides)
        _, after = leaders({code: sum(items.values()) for code, items in alternative.items()})
        if set(after) != set(first):
            changes.append(name + " → " + ("＋".join(GROUPS[code] for code in after) or "无已归类组"))
    label = "混合／待判"
    meets_gap = gap + 1e-9 >= rules["dominant_gap"]
    if not n:
        label = "无采获个体"
    elif not first:
        label = "摄食全部未归类"
    elif lead + 1e-9 >= rules["dominant_share"] and meets_gap and gap > 1 - coverage + 1e-9:
        label = TYPES[a]
    elif (lead + second >= rules["compound_combined_share"]
          and not meets_gap and coverage >= rules["compound_coverage"] and not changes):
        label = "＋".join(GROUPS[code] for code in (a, b)) + "复合型候选"
    bivalve_groups = {
        code: {taxon: weight for taxon, weight in groups[code].items()
               if taxon in traits and traits[taxon][3]}
        for code in ("2", "4")
    }
    bivalve_shares = {
        code: sum(items.values()) / totals[code] if totals[code] else 0.
        for code, items in bivalve_groups.items()
    }
    lead_is_bivalve = a in bivalve_shares and bivalve_shares[a] > .5
    if lead_is_bivalve and label in {TYPES["2"], TYPES["4"]}:
        items = bivalve_groups[a]
        first_bivalves = [taxon for taxon, weight in items.items() if weight == max(items.values())]
        has_feeding_evidence = all(traits[taxon][4] for taxon in first_bivalves)
        if food_source:
            label = "生产耦合型（浮游藻类滤食）"
        elif label == TYPES["4"] and (bivalve_weights or any(t in bivalve_overrides for t in first_bivalves)):
            label = ("生产耦合型（浮游藻类滤食亚型候选）" if has_feeding_evidence
                     else "生产耦合型（双壳类双属性，食源待核）")
        elif label == TYPES["2"] and has_feeding_evidence:
            label += "（浮游藻类滤食亚型候选）"
    return FeedingAssessment(groups, totals, order, first, coverage, changes, bivalve_shares, label)


def compare_feeding(count_label, mass_label):
    if mass_label is None:
        return "不可算"
    if count_label in PENDING_FEEDING:
        return "两者皆待判" if mass_label in PENDING_FEEDING else "仅质量"
    if mass_label in PENDING_FEEDING:
        return "仅个体数"
    return "一致" if count_label == mass_label else "不一致"


def diagnose(key, samples, counts, masses, traits, rules, food_source):
    area, n = sum(samples.values()), sum(counts.values())
    groups, totals, order, first, coverage, changes, bivalve_shares, label = assess_feeding(
        counts, traits, rules, food_source
    )
    a, b = order[:2]
    guild_total = sum(totals[code] for code in "1234")
    guild_probabilities = [totals[code] / guild_total for code in "1234" if totals[code]]
    det_taxon, det_top = top(groups["3"])
    dominant_taxon, dominant_count = top(counts)
    first_taxon, _ = top(groups[a])
    second_taxon, _ = top(groups[b])
    paired_mass = {taxon: (lower + upper) / 2 for taxon, (_, lower, upper) in masses.items()}
    total_mass = sum(paired_mass.values())
    mass = assess_feeding(paired_mass, traits, rules, food_source) if total_mass else None
    mass_label = mass.label if mass else None
    scored_taxa = sum(taxon in traits and traits[taxon][1] is not None for taxon in counts)
    return {
        **dict(zip(UNIT, key)), "samples": len(samples), "area_m2": area, "total_count": n,
        "feeding_top": "＋".join(GROUPS[code] for code in first),
        "feeding_top_taxa": first_taxon,
        "feeding_second": GROUPS[b] if totals[b] else "", "feeding_second_taxa": second_taxon,
        **{"share_" + code: totals[code] / n if n else None for code in GROUPS},
        "feeding_classified_coverage": coverage,
        "feeding_shannon": -sum(p * log(p) for p in guild_probabilities) / log(4) if guild_total else None,
        "detritus_density": totals["3"] / area, "detritus_without_top_density": (totals["3"] - det_top) / area,
        "detritus_top_taxa": det_taxon, "detritus_top_share": det_top / totals["3"] if totals["3"] else None,
        "community_top_taxa": dominant_taxon, "community_top_share": dominant_count / n if n else None,
        "low_top_dependence": 1 - dominant_count / n if n else None,
        "classification": label, "feeding_sensitivity": "；".join(changes),
        "algal_food_source": food_source,
        "bivalve_share_of_suspension": bivalve_shares["2"] if totals["2"] else None,
        "bivalve_share_of_plant_feeding": bivalve_shares["4"] if totals["4"] else None,
        **partial_bpc(masses, traits, area, n),
        **{"mass_share_" + code: mass.totals[code] / total_mass if mass else None for code in GROUPS},
        "classification_mass": mass_label,
        "weighting_agreement": compare_feeding(label, mass_label),
        "bpc_trait_coverage": scored_taxa / len(counts) if counts else None,
    }


def bpc_status(high, rank, units, cutoff, coverage, rules):
    if high == 0:
        return "已评估贡献为零"
    if units < rules["bpc_min_units"] or rank > cutoff:
        return "名次不足"
    if coverage < rules["bpc_coverage"]:
        return "覆盖不足"
    return "兼具底床再搬运潜力"


def rank_bpc(rows, rules):
    by_batch = defaultdict(list)
    for row in rows:
        row["bpc_legacy_status"] = "待判"
        if row["bpc_low"] is not None:
            by_batch[row["region"], row["batch"]].append(row)
    for group in by_batch.values():
        values = [(row["bpc_low"] + row["bpc_high"]) / 2 for row in group]
        legacy_values = [(row["bpc_legacy_low"] + row["bpc_legacy_high"]) / 2 for row in group]
        units = len(group)
        cutoff = ceil(units * rules["bpc_top_fraction"])
        for row, value, legacy_value in zip(group, values, legacy_values):
            rank = 1 + sum(v > value for v in values)
            legacy_rank = 1 + sum(v > legacy_value for v in legacy_values)
            row["bpc_rank"], row["bpc_rank_n"] = rank, units
            row["bpc_legacy_rank"] = legacy_rank
            coverage = min(row["bpc_individual_coverage"], row["bpc_mass_coverage"])
            row["bpc_status"] = bpc_status(row["bpc_high"], rank, units, cutoff, coverage, rules)
            row["bpc_legacy_status"] = bpc_status(row["bpc_legacy_high"], legacy_rank, units, cutoff, coverage, rules)


def validate_bivalve_rules(rules, traits):
    def validate(weights, field):
        if (
            not isinstance(weights, dict) or not set(weights) <= TYPES.keys()
            or not all(type(value) in (int, float) and 0 <= value <= 1 for value in weights.values())
            or not isclose(sum(weights.values()), 1)
        ):
            raise ValueError(f"{field}: 双壳类权重只允许组号 1–5、非负数且合计为 1")

    weights = rules.get("bivalve_feeding_weights")
    if weights is not None:
        validate(weights, "bivalve_feeding_weights")
    overrides = rules.get("bivalve_feeding_overrides", {})
    if not isinstance(overrides, dict):
        raise TypeError("bivalve_feeding_overrides 须为类群名到摄食权重的对象")
    for taxon, weights in overrides.items():
        validate(weights, f"bivalve_feeding_overrides/{taxon}")
        if taxon not in traits:
            print(f"警告：双壳类权重覆盖项 {taxon} 未在性状表中找到", file=sys.stderr)


RANK_SOURCE = {"门": "reviewed_phylum", "亚目": "reviewed_suborder", "种": "reviewed_species", "属": "reviewed_genus", "科": "reviewed_family",
               "总科": "reviewed_superfamily", "目": "reviewed_order", "纲": "reviewed_class",
               "待核": "reviewed_candidate"}
INFERRED = {"genus_prior", "family_prior"} | (set(RANK_SOURCE.values()) - {"reviewed_species"})


def apply_references(references, observations, traits, sources, rules, mode, orders):
    """Apply curated evidence before diagnosis, leaving the underlying specimen ID unchanged."""
    matched = {}
    rollback = {}
    fallback = references.get("_fallbacks", {})
    specific = rules.setdefault("bivalve_feeding_overrides", {})
    for name, info in observations.items():
        ref = references.get(info.scientific_name or name, {})
        if ref.get("label", name) != name or (ref.get("family") and info.family and info.family != ref["family"]):
            ref = {}
        current = traits.get(name, ({"U": 1}, None, None, False, ""))
        unknown = current[0].get("U") == 1 and sources[name] == "unknown"
        if unknown and not (ref.get("weights") or ref.get("group")):
            for level, value in (("genus", info.genus), ("family", info.family),
                                 ("order", orders.get(name)), ("class", info.taxon_class)):
                candidate = fallback.get(level, {}).get(value)
                if value and candidate:
                    ref = candidate
                    break
        family = ref.get("family") or ref.get("candidate_family")
        if (family and info.family and family != info.family) or (
                info.taxon_class and ref.get("candidate_class", info.taxon_class) != info.taxon_class):
            continue
        matched[name] = ref
        weights = ref.get("weights") or ({ref["group"]: 1.0} if ref.get("group") else {})
        if not weights or mode == "input":
            continue
        rank = ref["rank"]
        if mode == "species" and rank != "种":
            continue
        if not unknown and not ref.get("weights"):
            continue
        if rank != "种" and sources[name] in {"measured", "species_evidence"}:
            continue
        if (rank not in RANK_SOURCE or not isinstance(weights, dict) or not set(weights) <= TYPES.keys()
                or not all(type(v) in (int, float) and 0 <= v <= 1 for v in weights.values())
                or not isclose(sum(weights.values()), 1) or not ref["url"].startswith("https://")):
            raise ValueError(f"{name}: 参考分组或证据来源无效")
        if current[3]:
            if name in specific:
                continue
            specific[name] = weights
        for scenario, code in ref.get("alternatives", {}).items():
            if code not in TYPES or not scenario.strip():
                raise ValueError(f"{name}: 备选摄食方式无效")
            rules["feeding_scenarios"].setdefault(scenario, {})[name] = {code: 1.0}
        if (not current[3] and all(current[0].get(g, 0) == weights.get(g, 0) for g in GROUPS)
                and sources[name] in {"measured", "species_evidence"}):
            continue
        if rank != "种" and current[0] != weights:
            rollback[name] = current[0]
        traits[name] = (weights, *current[1:])
        sources[name] = RANK_SOURCE[rank]
    if rollback:
        rules["feeding_scenarios"]["撤回间接食性推断"] = rollback
    return matched


def add_audit(rows, counts, observations, traits, sources):
    for row in rows:
        counts_for_unit = counts[tuple(row[field] for field in UNIT)]
        unresolved = sorted(t for t in counts_for_unit if not observations[t].scientific_name)
        unclassified = sorted((t for t in counts_for_unit if t not in traits or traits[t][0].get("U", 0) > 0),
                              key=lambda t: (-counts_for_unit[t], t))
        inferred = [t for t in counts_for_unit if sources[t] in INFERRED]
        share = sum(counts_for_unit[t] for t in inferred) / row["total_count"] if row["total_count"] else None
        row.update(unclassified_taxa="；".join(unclassified[:5]), name_unresolved="；".join(unresolved),
                   inferred_taxon_count=len(inferred), inferred_individual_share=share,
                   inferred_high_share="是" if share is not None and share > .3 else "")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--traits", type=Path, help="可选。省略时仅依据证据库，无 M/R 评分")
    parser.add_argument("--rules", type=Path, default=CONFIG / "rules.json")
    parser.add_argument("--aliases", type=Path, default=CONFIG / "aliases.json")
    parser.add_argument("--merge-duplicate-taxa", action="store_true")
    parser.add_argument("--food-evidence", type=Path)
    parser.add_argument("--taxonomy", type=Path, default=DATA / "taxonomy_snapshot.csv")
    parser.add_argument("--crosswalk", type=Path, default=DATA / "vernacular_crosswalk.csv")
    parser.add_argument("--infer-guilds", action="store_true")
    parser.add_argument("--guild-priors", type=Path, default=CONFIG / "guild_priors.json")
    parser.add_argument("--guild-audit", type=Path, help="导出逐类群食性来源和学名解析状态")
    parser.add_argument("--unresolved-output", type=Path, help="导出未解析学名的类群 CSV")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report-dir", type=Path, help="导出离线结论页、整站结果、指数与补充判读")
    library = parser.add_mutually_exclusive_group()
    library.add_argument("--diet-library", type=Path, default=CONFIG / "diet_library.json")
    library.add_argument("--no-diet-library", dest="diet_library", action="store_const", const=None,
                         help="关闭种级食性证据补全，复核输入编码")
    parser.add_argument("--references", type=Path, default=CONFIG / "feeding_references.json")
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--reference-mode", choices=("literature", "species", "input"),
                         help="文献优先含间接推断、仅种级修正或不采用参考表修正")
    options.add_argument("--use-reviewed", dest="reference_mode", action="store_const", const="literature")

    args = parser.parse_args()
    try:
        output_paths = [path.resolve() for path in (args.output, args.guild_audit, args.unresolved_output) if path]
        if args.report_dir:
            import station_report
            output_paths.extend((args.report_dir / name).resolve() for name in station_report.FILES)
        input_paths = {path.resolve() for path in (
            args.samples, args.traits, args.rules, args.aliases, args.food_evidence,
            args.taxonomy, args.crosswalk, args.guild_priors, args.diet_library, args.references,
        ) if path}
        if len(set(output_paths)) != len(output_paths) or input_paths.intersection(output_paths):
            raise ValueError("各输出文件须使用不同路径，且须与输入文件分开")
        rules = json.loads(args.rules.read_text(encoding="utf-8-sig"))
        aliases = read_aliases(args.aliases)
        taxonomy = read_taxonomy(args.taxonomy, args.crosswalk, aliases)
        diets = read_diets(args.diet_library, taxonomy) if args.diet_library else {}
        trait_names, observations, sources = {}, {}, {}
        traits = read_traits(args.traits, aliases, taxonomy, trait_names, sources) if args.traits else {}
        validate_bivalve_rules(rules, traits)
        points = {} if args.report_dir else None
        samples, counts, masses = read_observations(
            args.samples, aliases, args.merge_duplicate_taxa, taxonomy, observations, points
        )
        priors = json.loads(args.guild_priors.read_text(encoding="utf-8-sig")) if args.infer_guilds else {}
        original = {t: value[0] for t, value in traits.items()}
        complete_traits(traits, trait_names, observations, sources, priors, diets)
        references = json.loads(args.references.read_text(encoding="utf-8-sig"))
        if not args.reference_mode:
            args.reference_mode = "literature" if args.references == CONFIG / "feeding_references.json" else "input"
        orders = {}
        if references.get("_fallbacks", {}).get("order"):
            for item in read_csv(args.samples, ()):
                if item.get("order"):
                    label = item.get("taxon") or item.get("scientific_name")
                    key = aliases.get(label, label)
                    if orders.setdefault(key, item["order"]) != item["order"]:
                        raise ValueError(f"{key}: 目级信息冲突")
        matched = apply_references(references, observations, traits, sources, rules, args.reference_mode, orders)
        evidence = {}
        if args.food_evidence:
            for row in read_csv(args.food_evidence, (*UNIT, "source")):
                key = key_for(row)
                if key in evidence or key not in samples or not row["source"]:
                    raise ValueError(f"{key}: 食源证据重复、为空或无匹配站位")
                evidence[key] = row["source"]
        if not samples:
            raise ValueError("样方表没有数据")
        rows = [diagnose(key, samples[key], counts[key], masses[key], traits, rules, evidence.get(key, ""))
                for key in sorted(samples)]
        rank_bpc(rows, rules)
        add_audit(rows, counts, observations, traits, sources)
        if args.report_dir:
            station_report.build(sys.modules[__name__], args, samples, counts, masses, points, traits,
                                 rules, rows, observations, sources, original, diets, matched, aliases)
        for level in ("species_evidence", "genus_prior", "family_prior"):
            assigned = sorted(t for t in observations if sources[t] == level)
            if assigned:
                print(f"{level} 补全 {len(assigned)} 个类群：{'、'.join(assigned)}", file=sys.stderr)
        for destination, unresolved_only in ((args.guild_audit, False), (args.unresolved_output, True)):
            if destination:
                with destination.open("w", encoding="utf-8-sig", newline="") as file:
                    audit = csv.writer(file)
                    audit.writerow(("taxon", "scientific_name", "phylum", "class", "family", "genus", "guild_source",
                                    *WEIGHTS.values()))
                    for taxon, info in sorted(observations.items()):
                        if not unresolved_only or not info.scientific_name:
                            weights = traits[taxon][0] if taxon in traits else {"U": 1}
                            audit.writerow((taxon, *info, sources[taxon], *(weights.get(code, 0) for code in GROUPS)))
        with args.output.open("w", encoding="utf-8-sig", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
