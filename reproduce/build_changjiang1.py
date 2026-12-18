"""Reproduce the Changjiang1 survey from local count and paired-biomass workbooks."""

import argparse
import csv
import json
import subprocess
import sys
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from io import BytesIO
from pathlib import Path
from zipfile import BadZipFile, ZipFile

from build_inputs import (
    CHANGJIANG2_BIVALVES,
    DATA,
    ROOT,
    SAMPLE_FIELDS,
    TRAIT_FIELDS,
    changjiang2_trait_rows,
    count,
    named_workbook_rows,
    workbook_rows,
    write_table,
)

REGION = "长江口数据1"
SAMPLE_KEY = ("采样期", "原始站位", "生境细分", "样方标号")
MASS_KEY = ("批次", "站位", "生境", "样方", "类群")
LARVAE = "昆虫幼虫"
# For each spring habitat: name column, first count column, mass name column and first mass column (zero-based).
SPRING_LAYOUTS = {
    "S1": ((0, 1, 16, 17), (0, 8, 16, 21)),
    "S2": ((1, 3, 20, 21), (1, 12, 25, 26)),
    "S3": ((0, 1, 18, 22), (0, 10, 18, 26)),
}


def survey_rows(source_region, path, sheet, year, batch_field, fields):
    for row in named_workbook_rows(path, sheet, "区域", batch_field, *fields):
        if row.get("区域") == source_region and row.get(batch_field, "").startswith(year):
            yield row


def raw_2019_samples(path):
    with ZipFile(path) as archive:
        for month in ("05", "10"):
            sources = [name for name in archive.namelist() if f"2019.{month}" in name and name.endswith(".xlsx")]
            if len(sources) != 1:
                raise ValueError(f"2019.{month} 在原始压缩包中应有一份工作簿")
            data = BytesIO(archive.read(sources[0]))
            for station, layouts in SPRING_LAYOUTS.items():
                for habitat, spring_layout in zip(("光", "草"), layouts):
                    sheet = station if month == "05" else station + habitat
                    layout = spring_layout if month == "05" else (1, 3, 11, 12)
                    name_col, start, mass_name, mass_start = layout
                    header, *rows = workbook_rows(data, sheet)
                    taxa = [row for row in rows if len(row) > name_col and row[name_col]]
                    larvae = [row for row in taxa if row[name_col] == LARVAE]
                    if len(larvae) > 1:
                        raise ValueError(f"{sheet}: 原表昆虫幼虫有多行")
                    larva = larvae[0] if larvae else []
                    for offset in range(4):
                        col = start + offset
                        sample = ("2019" + month, station, habitat, header[col])
                        total = sum(count(row[col]) for row in taxa if len(row) > col)
                        individuals = count(larva[col]) if len(larva) > col else 0
                        mass_col = mass_start + offset
                        mass = None
                        if len(larva) > mass_col and larva[mass_name] == LARVAE and larva[mass_col]:
                            expected = "光5" if sample == ("201905", "S2", "光", "光5右") else sample[-1]
                            if header[mass_col] != expected:
                                raise ValueError(f"原表称重栏与计数样方编号不一致：{sample}")
                            value = Decimal(larva[mass_col])
                            if value > 0:
                                mass = (value, value)
                        yield sample, total, individuals, mass


def sample_rows(observations, bpc, year, archive=None, source_region=REGION):
    area = {}
    unit_totals = {}
    unit_fields = (*SAMPLE_KEY[:3], "有效样方数", "采样面积 m²", "总个体数")
    for row in survey_rows(source_region, observations, "站位批次功能", year, unit_fields[0], unit_fields[1:]):
        unit = tuple(row.get(field, "") for field in SAMPLE_KEY[:3])
        area[unit] = Decimal(row["采样面积 m²"]) / count(row["有效样方数"])
        unit_totals[unit] = (count(row["有效样方数"]), count(row["总个体数"]))

    ledger = {}
    for row in survey_rows(source_region, observations, "样方台账", year, SAMPLE_KEY[0], (*SAMPLE_KEY[1:], "总个体")):
        sample = tuple(row.get(field, "") for field in SAMPLE_KEY)
        if sample in ledger or not sample[-1]:
            raise ValueError(f"样方台账编号为空或重复：{sample}")
        ledger[sample] = count(row["总个体"])

    counts = defaultdict(Counter)
    fields = (*SAMPLE_KEY[1:], "分析类群", "个体数")
    for row in survey_rows(source_region, observations, "正计数明细", year, SAMPLE_KEY[0], fields):
        counts[tuple(row.get(field, "") for field in SAMPLE_KEY)][row["分析类群"]] += count(row["个体数"])
    if not ledger or counts.keys() - ledger.keys():
        raise ValueError(f"{year} 年缺样方台账，或计数明细包含台账外样方，请核对 --source-region 和年份")

    paired_counts = Counter()
    paired_masses = defaultdict(lambda: (Decimal(0), Decimal(0)))
    mass_fields = (*MASS_KEY[1:], "配对个体", "原表质量下界 g", "原表质量上界 g")
    for row in survey_rows(source_region, bpc, "称重配对", year, MASS_KEY[0], mass_fields):
        key = tuple(row.get(field, "") for field in MASS_KEY)
        individuals = count(row["配对个体"])
        low, high = (Decimal(row[field]) for field in mass_fields[-2:])
        if not 0 <= low <= high or not high or not individuals:
            raise ValueError(f"配对记录的质量区间或个体数无效：{key}")
        paired_counts[key] += individuals
        old_low, old_high = paired_masses[key]
        paired_masses[key] = old_low + low, old_high + high

    for key, paired in paired_counts.items():
        if counts.get(key[:4], {}).get(key[4]) != paired:
            raise ValueError(f"配对称重的个体数与计数明细不一致：{key}")

    observed_totals = defaultdict(lambda: [0, 0])
    rows = []
    for sample, expected_count in sorted(ledger.items()):
        unit = sample[:3]
        if sum(counts[sample].values()) != expected_count or unit not in area:
            raise ValueError(f"样方台账与站位或计数明细不一致：{sample}")
        observed_totals[unit][0] += 1
        observed_totals[unit][1] += expected_count
        prefix = (REGION, *sample, area[unit])
        if not expected_count:
            rows.append((*prefix, "", 0, "", ""))
        for taxon, individuals in sorted(counts[sample].items()):
            mass = paired_masses.get((*sample, taxon), ("", ""))
            rows.append((*prefix, taxon, individuals, *mass))
    if unit_totals != {unit: tuple(totals) for unit, totals in observed_totals.items()}:
        raise ValueError("样方台账与站位汇总的样方数或个体数不一致")
    extra = extra_paired = 0
    if archive:
        original = list(raw_2019_samples(archive))
        if len(original) != len(ledger) or {item[0] for item in original} != ledger.keys():
            raise ValueError("2019 原表与样方台账的样方编号不一致")
        for sample, total, larvae, mass in original:
            previously_listed = counts[sample][LARVAE]
            missing = larvae - previously_listed
            if missing < 0 or ledger[sample] + missing != total:
                raise ValueError(f"2019 原表与台账的个体差异无法用昆虫幼虫解释：{sample}")
            if missing:
                if previously_listed:
                    raise ValueError(f"2019 原表昆虫幼虫有部分记录已进入台账：{sample}")
                rows.append((REGION, *sample, area[sample[:3]], LARVAE, missing, *(mass or ("", ""))))
                extra += missing
                extra_paired += missing if mass else 0
    print(f"{len(ledger)} 个样方，{sum(ledger.values()) + extra} 个体，"
          f"{sum(paired_counts.values()) + extra_paired} 个可配对称重")
    if archive:
        print(f"原表补入 {extra} 个昆虫幼虫，其中 {extra_paired} 个可配对称重")
    return rows, len(unit_totals)


def check_expected(result, expected):
    def keyed(path):
        units = {}
        with path.open(encoding="utf-8-sig", newline="") as file:
            for row in csv.DictReader(file):
                key = (row["batch"], row["station"], row["habitat"])
                if key in units:
                    raise ValueError(f"{path} 重复单元 {key}")
                units[key] = row
        return units

    actual, baseline = keyed(result), keyed(expected)
    if actual.keys() != baseline.keys() or len(baseline) != 12:
        raise ValueError(f"2019 年预期 12 个单元，差异为 {actual.keys() ^ baseline.keys()}")
    changed = [f"{key} {field}" for key, row in baseline.items()
               for field, value in row.items() if actual[key][field] != value]
    if changed:
        raise ValueError(f"默认口径与预期结果有 {len(changed)} 处差异，首处为 {changed[0]}")
    print(f"默认口径与预期结果一致，已核对 {sum(map(len, baseline.values()))} 个字段值")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--year", choices=("2019", "2023", "2024"), default="2019")
    parser.add_argument("--source-region", default=REGION, help="原工作簿区域列的值，输出仍使用长江口数据1")
    parser.add_argument("--observations", type=Path, required=True, help="含样方台账与正计数明细的摄食分工工作簿")
    parser.add_argument("--feeding", type=Path, required=True, help="MacroTraits 双口径工作簿")
    parser.add_argument("--bpc", type=Path, required=True, help="含类群性状及证据与称重配对的工作簿")
    parser.add_argument("--archive-2019", type=Path, help="含春秋两份原表的长江口数据1 2019 ZIP")
    parser.add_argument("--check-expected", action="store_true", help="核对随附的 2019 年默认口径预期结果")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    if args.check_expected and args.year != "2019":
        parser.error("--check-expected 仅适用于 2019 年")
    if (args.year == "2019") != bool(args.archive_2019):
        parser.error("2019 年复算须用 --archive-2019 指定原始调查压缩包")

    try:
        rows, expected_units = sample_rows(args.observations, args.bpc, args.year, args.archive_2019, args.source_region)
        crosswalk = DATA / "vernacular_crosswalk.csv"
        bivalves = set(CHANGJIANG2_BIVALVES)
        if crosswalk.exists():
            with crosswalk.open(encoding="utf-8-sig", newline="") as file:
                bivalves.update(row["chinese_name"] for row in csv.DictReader(file)
                                if row["class_latin"] == "Bivalvia"
                                and row["match_status"] in {"confirmed", "higher_rank"})
        else:
            with (DATA / "taxonomy_snapshot.csv").open(encoding="utf-8-sig", newline="") as file:
                bivalves.update(row["taxon"] for row in csv.DictReader(file)
                                if row["class"] == "Bivalvia" and row["matched"])
        aliases = json.loads((ROOT / "config" / "aliases.json").read_text(encoding="utf-8-sig"))
        out = args.output_dir or ROOT / "local" / f"changjiang1-{args.year}"
        out.mkdir(parents=True, exist_ok=True)
        samples, traits, result = (out / name for name in ("samples.csv", "traits.csv", "result.csv"))
        write_table(samples, SAMPLE_FIELDS, rows)
        taxa = {row[6] for row in rows}
        write_table(traits, TRAIT_FIELDS, changjiang2_trait_rows(
            taxa, args.feeding, args.bpc, aliases, apply_changjiang2_scenarios=False, bivalve_taxa=bivalves,
        ))
        subprocess.run([
            sys.executable, "-B", str(ROOT / "src" / "diagnose.py"), "--samples", str(samples),
            "--traits", str(traits), "--output", str(result), "--guild-audit", str(out / "guild-audit.csv"),
            "--unresolved-output", str(out / "unresolved.csv"),
        ], check=True)
        with result.open(encoding="utf-8-sig", newline="") as file:
            units = sum(1 for _ in csv.DictReader(file))
        if units != expected_units:
            raise ValueError(f"{result}: 预期 {expected_units} 个单元，实际 {units} 个")
        if args.check_expected:
            check_expected(result, ROOT / "examples" / "changjiang1-2019-expected.csv")
        print(f"{units} 个单元 → {result}")
    except (OSError, ValueError, KeyError, InvalidOperation, BadZipFile, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
