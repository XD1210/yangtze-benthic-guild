"""Prepare and run the Changjiang2 and Wadden Sea reference datasets."""

import argparse
import csv
import hashlib
import json
import posixpath
import re
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree
from zipfile import BadZipFile, ZipFile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
WADDEN_SOURCE = DATA / "macrozoobenthos_wadden_sea_2019.csv"
WADDEN_SHA256 = "84ade7a8340ef97dde1ebab8af292347b032cb1dcf2738b946604f259064b30c"
SAMPLE_FIELDS = ("region", "batch", "station", "habitat", "sample", "area_m2", "taxon", "count",
                 "mass_min_g", "mass_max_g")
TRAIT_FIELDS = ("taxon", "weight_1", "weight_2", "weight_3", "weight_4", "weight_omnivore", "weight_U",
                "mobility_min", "mobility_max", "reworking_min", "reworking_max", "bivalve",
                "guild_source", "摄食参照名", "摄食匹配", "摄食来源", "摄食原库参考编号",
                "摄食依据等级", "摄食说明", "BPc参照名", "BPc匹配", "BPc来源", "BPc参照AphiaID", "BPc附表PDF页")
CHANGJIANG2_BATCHES = ("20221125", "20230401", "20230715", "20230928")
CHANGJIANG2_STATIONS = ("D2-A", "D2-B", "D2-C", "D2-D", "D2-E", "D2-F")
CHANGJIANG2_BIVALVES = {"彩虹明樱蛤", "焦河篮蛤", "河蚬", "螠蛏", "毛蚶", "泥蚶", "缢蛏", "四角蛤蜊",
                   "菲律宾蛤仔", "文蛤", "尖紫蛤", "青蛤", "秀丽薄壳蛤"}
SHEET_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL_NS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(fields)
        writer.writerows(rows)


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        yield from csv.reader(file)


def count(value):
    number = float(value or 0)
    if not number.is_integer() or number < 0:
        raise ValueError(f"个体数须为非负整数：{value!r}")
    return int(number)


def wadden_rows(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != WADDEN_SHA256:
        raise ValueError(f"{path}: 数据校验值与归档版本不同")
    pooled = {}
    with path.open(encoding="utf-8-sig", newline="") as file:
        for row in csv.DictReader(file, delimiter=";"):
            station = row["station"]
            if row["measurementID"] == "Sp_TC_IV_spr_87" and row["scientific_name"] == "Manayunkia aestuarina":
                station = "IV"
            batch = row["sample_collection_date"][:4] + "-" + row["season"]
            key = (row["island"], batch, row["transect"] + "-" + station, "", row["measurementID"], 0.0078,
                   row["scientific_name"])
            n = count(row["abundance"])
            mass = float(row["biomass_g"]) if row["biomass_g"] not in {"", "NA"} else None
            old_n, old_mass = pooled.get(key, (0, 0.0))
            pooled[key] = (old_n + n, old_mass + mass if mass is not None and old_mass is not None else None)
    for key, (n, mass) in sorted(pooled.items()):
        value = mass if mass is not None and mass > 0 else ""
        yield (*key, n, value, value)


def changjiang2_sheets(args):
    if args.changjiang2_exports:
        for batch in CHANGJIANG2_BATCHES:
            for station in CHANGJIANG2_STATIONS:
                path = args.changjiang2_exports / f"{batch}-{station}.csv"
                yield batch, station, list(csv_rows(path))
        return
    if args.xls_library:
        # ArcGIS installations may bundle an older version of xlrd that expects time.clock.
        import time

        sys.path.append(str(args.xls_library))
        if not hasattr(time, "clock"):
            time.clock = time.perf_counter
    try:
        import xlrd
    except ImportError as error:
        raise ValueError("读取 .xls 压缩包须有 xlrd。亦可通过 --changjiang2-exports 使用站表 CSV。") from error
    with ZipFile(args.changjiang2_archive) as data:
        for batch in CHANGJIANG2_BATCHES:
            date = f"{batch[:4]}.{batch[4:6]}.{batch[6:]}"
            entries = [name for name in data.namelist() if Path(name).name.startswith(date)
                       and name.lower().endswith(".xls")]
            if len(entries) != 1:
                raise ValueError(f"{args.changjiang2_archive}: {date} 应对应一个 .xls 站表工作簿")
            book = xlrd.open_workbook(file_contents=data.read(entries[0]), on_demand=True)
            try:
                # 站表工作簿的前 6 个 sheet 按调查站位顺序排列，按顺序对应到中性站号。
                names = book.sheet_names()[:len(CHANGJIANG2_STATIONS)]
                if len(names) < len(CHANGJIANG2_STATIONS):
                    raise ValueError(f"{entries[0]}: 站表工作簿的 sheet 数不足")
                for station, sheet_name in zip(CHANGJIANG2_STATIONS, names):
                    sheet = book.sheet_by_name(sheet_name)
                    yield batch, station, [sheet.row_values(i) for i in range(min(63, sheet.nrows))]
            finally:
                book.release_resources()


def changjiang2_rows(sheets):
    for batch, station, rows in sheets:
        if len(rows) < 63 or len(rows[0]) < 30:
            raise ValueError(f"{batch}/{station}: 预期前 63 行含原表计数和称重区块")
        for col, sample in enumerate(rows[0][1:13], 1):
            if not sample:
                raise ValueError(f"{batch}/{station}: 第 {col + 1} 列无样方编号")
            prefix = ("长江口数据2", batch, station, ("低", "中", "高")[(col - 1) // 4], sample, 0.0625)
            occupied = False
            for cells in rows[1:63]:
                n = count(cells[col] if len(cells) > col else "")
                if not n:
                    continue
                taxon = str(cells[0]).strip()
                if not taxon:
                    raise ValueError(f"{batch}/{station}/{sample}: 个体数为正但类群名为空")
                mass = str(cells[col + 17] if len(cells) > col + 17 else "").strip()
                lower = upper = ""
                if mass.startswith("<"):
                    lower, upper = 0, float(mass[1:])
                elif mass and float(mass) > 0:
                    lower = upper = float(mass)
                yield (*prefix, taxon, n, lower, upper)
                occupied = True
            if not occupied:
                yield (*prefix, "", 0, "", "")


def workbook_rows(path, sheet_name):
    if isinstance(path, Path) and path.suffix.lower() == ".csv":
        yield from csv_rows(path)
        return
    with ZipFile(path) as book:
        workbook = ElementTree.fromstring(book.read("xl/workbook.xml"))
        sheets = {sheet.get("name"): sheet.get(REL_NS + "id")
                  for sheet in workbook.findall(f"{SHEET_NS}sheets/{SHEET_NS}sheet")}
        relations = ElementTree.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        targets = {rel.get("Id"): rel.get("Target") for rel in relations}
        target = targets[sheets[sheet_name]]
        sheet_path = target.lstrip("/") if target.startswith("/") else posixpath.join("xl", target)
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            table = ElementTree.fromstring(book.read("xl/sharedStrings.xml"))
            strings = ["".join(text.text or "" for text in item.iter(SHEET_NS + "t")) for item in table]
        with book.open(sheet_path) as file:
            for _, row in ElementTree.iterparse(file, events=("end",)):
                if row.tag != SHEET_NS + "row":
                    continue
                values = []
                for cell in row.findall(SHEET_NS + "c"):
                    col = 0
                    for char in cell.get("r"):
                        if char.isdigit():
                            break
                        col = 26 * col + ord(char) - ord("A") + 1
                    values.extend([""] * (col - len(values) - 1))
                    value = cell.findtext(SHEET_NS + "v", "")
                    if cell.get("t") == "s":
                        value = strings[int(value)]
                    elif cell.get("t") == "inlineStr":
                        value = "".join(text.text or "" for text in cell.iter(SHEET_NS + "t"))
                    values.append(value)
                yield values
                row.clear()


def named_workbook_rows(path, sheet, *required):
    rows = iter(workbook_rows(path, sheet))
    for header in rows:
        if set(required) <= set(header):
            for row in rows:
                yield dict(zip(header, row))
            return
    raise ValueError(f"{path}/{sheet}: 缺少表头 {required}")


def changjiang2_trait_rows(taxa, feeding_path, bpc_path, aliases=None, *, baseline=False, mr_scenario=False,
                       apply_changjiang2_scenarios=True, bivalve_taxa=CHANGJIANG2_BIVALVES):
    aliases = aliases or {}
    feeding = {r["分析类群"]: r for r in
               named_workbook_rows(feeding_path, "AphiaID与编码对照", "分析类群", "证据调整组权重")}
    bpc = {r["分析类群"]: r for r in
           named_workbook_rows(bpc_path, "类群性状及证据", "分析类群", "M下界", "M上界", "R下界", "R上界")}
    references = {}
    if feeding_path.suffix.lower() != ".csv":
        for row in named_workbook_rows(feeding_path, "库内原记录与引文", "分析类群", "Reference.ID", "发布 DOI"):
            if row.get("Reference.ID"):
                references.setdefault(row["分析类群"], set()).add(row["Reference.ID"])
    review = json.loads((ROOT / "config" / "changjiang2_trait_review.json").read_text(encoding="utf-8"))
    changes = review["feeding"] if apply_changjiang2_scenarios and not baseline else {}
    candidates = review["mr_scenario"] if mr_scenario else {}
    names = {aliases.get(name, name) for name in taxa if name}
    for name in sorted(names):
        f = feeding.get(name, {})
        b = bpc.get(name, {})
        crab_omnivore = apply_changjiang2_scenarios and name == "谭氏泥蟹"
        original = "5 100%" if crab_omnivore else f.get("证据调整组权重")
        weights = {group: float(pct)
                   for group, pct in re.findall(r"([1-5U]) (\d+(?:\.\d+)?)%", original or "U 100%")}
        total = sum(weights.values())
        if not 99 <= total <= 101:
            raise ValueError(f"{name}: 原性状表权重合计偏离 100%：{total}")
        weights = {group: weights.get(group, 0) / total for group in "12345U"}
        source = f.get("补充文献链接") or ("https://doi.org/10.5281/zenodo.24318255" if references.get(name) else "")
        method = f.get("编码来源", "")
        legacy = f"{feeding_path.name}／AphiaID与编码对照" if f else "来源缺失"
        guild_source = "unknown" if weights["U"] == 1 else "measured" if "种级" in method else "assumed"
        grade, note = "", f.get("说明", "")
        if crab_omnivore:
            guild_source, method = "assumed", "项目组 v0.3 长江口数据2杂食情景"
            note = f"模型沿用杂食情景。来源工作簿权重 {f.get('证据调整组权重', '')}。{note}"
        if name in changes:
            item = changes[name]
            weights = item["weights"]
            grade, note = item["grade"], f"原权重 {original}。{item['note']}"
            source = item["reference"] or "来源缺失"
            guild_source = "measured" if grade in {"A", "B"} else "assumed"
            method = "种级食性复核" if guild_source == "measured" else "项目组情景赋值"
        scores = tuple(b.get(key, "") for key in ("M下界", "M上界", "R下界", "R上界"))
        scores = tuple(float(value) for value in scores) if all(scores) else ("",) * 4
        bpc_ref = b.get("采用鉴定层级", "")
        bpc_source = b.get("主要来源链接", "") or "来源缺失"
        bpc_method = b.get("数字评分来源") or "无完整 M/R"
        bpc_id = b.get("匹配AphiaID", "")
        pages = "；".join(re.findall(r"PDF第\d+页", b.get("Queirós 表1 原记录", "")))
        if apply_changjiang2_scenarios and name == "拟沼螺":
            scores, bpc_ref, bpc_source = (2, 2, 1, 1), "Assiminea sp.", "项目组 v0.3 长江口数据2复算情景"
            bpc_method = "既有情景"
        if not scores[0] and name in candidates:
            scores, bpc_ref, bpc_source = candidates[name]
            bpc_method, bpc_id, pages = "M/R 情景参照", "", ""
        yield (name, *(weights.get(group, 0) for group in "12345U"), *scores, int(name in bivalve_taxa),
               guild_source, f.get("库内种名") or f.get("参考学名", ""), method or "待核",
               source if grade else "；".join(filter(None, (source, legacy))),
               "；".join(sorted(references.get(name, []))), grade, note,
               bpc_ref, bpc_method, bpc_source, bpc_id, pages)


def run_model(samples, traits, result, expected_units):
    subprocess.run([
        sys.executable, "-B", str(ROOT / "src" / "diagnose.py"), "--samples", str(samples),
        "--traits", str(traits), "--output", str(result),
    ], check=True)
    with result.open(encoding="utf-8-sig", newline="") as file:
        rows = csv.DictReader(file)
        units = sum(1 for _ in rows)
    if units != expected_units:
        raise ValueError(f"{result}: 预期 {expected_units} 个单元，实际 {units} 个")
    print(f"{units} 个单元 → {result}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=("wadden", "changjiang2", "both"))
    parser.add_argument("--output-dir", type=Path, default=ROOT / "local" / "reproduction")
    changjiang2 = parser.add_mutually_exclusive_group()
    changjiang2.add_argument("--changjiang2-archive", type=Path, help="本地长江口数据2原始 .xls 压缩包")
    changjiang2.add_argument("--changjiang2-exports", type=Path, help="本地长江口数据2站表 CSV 导出目录")
    parser.add_argument("--xls-library", type=Path, help="已安装 xlrd 的目录，可留空")
    parser.add_argument("--changjiang2-traits", type=Path, help="本地现成的模型性状 CSV")
    parser.add_argument("--changjiang2-feeding", type=Path, help="本地摄食工作簿或导出的对应工作表 CSV")
    parser.add_argument("--changjiang2-bpc", type=Path, help="本地 M/R 工作簿或导出的对应工作表 CSV")
    parser.add_argument("--changjiang2-baseline", action="store_true", help="生成性状时保留 v0.3 摄食权重")
    parser.add_argument("--changjiang2-mr-scenario", action="store_true", help="只为缺失 M/R 加入文献参照情景")
    args = parser.parse_args()
    do_changjiang2 = args.dataset in ("changjiang2", "both")
    if do_changjiang2:
        if not args.changjiang2_archive and not args.changjiang2_exports:
            parser.error("长江口数据2需要 --changjiang2-archive 或 --changjiang2-exports")
        if args.changjiang2_traits and (args.changjiang2_feeding or args.changjiang2_bpc):
            parser.error("长江口数据2请指定一份性状 CSV 或两个性状来源文件")
        if not args.changjiang2_traits and not (args.changjiang2_feeding and args.changjiang2_bpc):
            parser.error("长江口数据2需要 --changjiang2-traits，或同时指定 --changjiang2-feeding 和 --changjiang2-bpc")
        if args.changjiang2_traits and (args.changjiang2_baseline or args.changjiang2_mr_scenario):
            parser.error("长江口数据2性状情景开关需要摄食和 M/R 来源文件")
    try:
        out = args.output_dir
        out.mkdir(parents=True, exist_ok=True)
        if args.dataset in ("wadden", "both"):
            samples = out / "wadden-samples.csv"
            write_table(samples, SAMPLE_FIELDS, wadden_rows(WADDEN_SOURCE))
            run_model(samples, DATA / "wadden-traits.csv", out / "wadden-result.csv", 54)
        if do_changjiang2:
            aliases = json.loads((ROOT / "config" / "aliases.json").read_text(encoding="utf-8-sig"))
            rows = list(changjiang2_rows(changjiang2_sheets(args)))
            samples = out / "changjiang2-samples.csv"
            write_table(samples, SAMPLE_FIELDS, rows)
            traits = args.changjiang2_traits or out / "changjiang2-traits.csv"
            if not args.changjiang2_traits:
                taxa = {row[6] for row in rows}
                write_table(traits, TRAIT_FIELDS, changjiang2_trait_rows(
                    taxa, args.changjiang2_feeding, args.changjiang2_bpc, aliases, baseline=args.changjiang2_baseline,
                    mr_scenario=args.changjiang2_mr_scenario,
                ))
            run_model(samples, traits, out / "changjiang2-result.csv", 72)
    except (OSError, ValueError, KeyError, BadZipFile, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
