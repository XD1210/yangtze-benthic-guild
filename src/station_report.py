"""Offline station synthesis. All calculations use validated model inputs."""
import csv
import itertools
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

FILES = ("index.html", "stations.csv", "index.csv", "review.csv", "encoding.csv", "evidence.csv", "contributions.csv")
ALPHA = 0.05
CODES = "12345"


def entropy(p):
    return -sum(x * math.log(x) for x in p if x > 0)


def weights_for(units, mass, weight):
    amount = "grams" if mass else "total_count"
    return [1 if weight == "equal" else u[amount if weight == "amount" else "area_m2"] for u in units]


def index(units, mass, weight):
    """Hill q=1 on the classified fraction. Keep the same five-group scale across surveys."""
    prefix = "mass_share_" if mass else "share_"
    weights = weights_for(units, mass, weight)
    parts = [[r[prefix + c] or 0 for c in CODES] for r in units]
    valid = [w * sum(row) for w, row in zip(weights, parts)]
    total = sum(valid)
    if not total:
        return None
    p = [sum(w * x for w, x in zip(weights, group)) / total for group in zip(*parts)]
    h = entropy(p)
    within = sum(t * entropy([x / sum(row) for x in row]) for t, row in zip(valid, parts) if t) / total
    n = sum(x > 0 for x in p)
    effective = math.exp(h)
    return {"score": round(max(0, effective - 1) * 25, 2), "rich": n, "even": round(effective / n, 4),
            "effective": round(effective, 4), "beta": round(math.exp(h - within), 4),
            "coverage": round(total / sum(weights), 4), "valid": sum(t > 0 for t in valid),
            "shares": [round(x, 6) for x in p]}


def paired_p(deltas):
    # Conditional two-sided swap test. The denominator is invariant to swaps.
    terms = [x for x in deltas if abs(x) > 1e-12]
    if len(terms) > 16:
        return None
    observed = abs(math.fsum(terms))
    extreme = sum(abs(math.fsum(x * s for x, s in zip(terms, signs))) >= observed - 1e-12
                  for signs in itertools.product((-1, 1), repeat=len(terms)))
    return extreme / 2 ** len(terms)


def compare(blocks, order):
    # All 10 pairs protect against picking the leading group on the same data.
    tests = {}
    for i, j in itertools.combinations(order, 2):
        delta = [b[i] - b[j] for b in blocks]
        tests[i, j] = {"win": sum(x > 1e-12 for x in delta),
                       "loss": sum(x < -1e-12 for x in delta), "raw": paired_p(delta)}
    if any(t["raw"] is None for t in tests.values()):
        return {}
    previous = 0
    for k, t in enumerate(sorted(tests.values(), key=lambda x: x["raw"])):
        previous = min(1, max(previous, (len(tests) - k) * t["raw"]))
        t["adj"] = previous
    return tests


def classify(model, rules, sc, shares, tests):
    first, second = sc.order[:2]
    gap = shares[first] - shares[second]
    close = [model.GROUPS[g] for g in sc.order if shares[g] > 0 and
             shares[first] - shares[g] + 1e-9 < rules["dominant_gap"]]
    significant = tests and all(tests[first, g]["adj"] < ALPHA and shares[first] > shares[g]
                      for g in sc.order[1:])
    if significant and gap > shares["U"] + 1e-9 and not sc.changes:
        return "补充主导", model.TYPES[first]
    if len(close) >= 2:
        if sc.coverage < rules["compound_coverage"]:
            return "待判", "多组接近，归类覆盖不足"
        return "混合功能型", "＋".join(close) + ("（编码敏感）" if sc.changes else "")
    if gap <= shares["U"] + 1e-9:
        return "待判", "未归类占比足以抵消领先幅度"
    if sc.changes:
        return "待判", "首位随编码改变"
    return "首位倾向", model.GROUPS[first] + ("居首，未达到显著主导" if tests else "居首，非零差超过16，未检验")


def save(path, rows, fields=None):
    with path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def review(model, row, blocks, traits, rules, mass, level, name):
    mode = "配对质量" if mass else "个体数"
    amounts = Counter()
    for block in blocks:
        amounts.update(block)
    sc = model.assess_feeding(amounts, traits, rules, row["algal_food_source"])
    label = row["classification_mass" if mass else "classification"] or "无配对质量"
    result = {"区域": row["region"], "日期": row["batch"], "站位": row["station"], "层级": level,
              "单元": name, "口径": mode, "样方数": len(blocks), "总个体": row["total_count"],
              "配对克数": row["grams"], "缺称重个体": row["missing"], "原判定": label,
              "补充判读": label, "说明": "", "归类覆盖": sc.coverage,
              "编码敏感": "；".join(sc.changes),
              "首位": "＋".join(model.GROUPS[g] for g in sc.first), "检验": ""}
    shares = {g: row[("mass_" if mass else "") + "share_" + g] for g in model.GROUPS}
    result.update({model.GROUPS[g]: x for g, x in shares.items()})
    tests = {}
    if label == "混合／待判":
        groups = [model.assess_feeding(b, traits, rules, "").totals for b in blocks]
        tests = compare(groups, sc.order)
        result["检验"] = "双侧配对置换＋Holm" if tests else "非零差超过16，跳过整组检验"
        result["补充判读"], result["说明"] = classify(model, rules, sc, shares, tests)
    first = sc.order[0]
    for i, g in enumerate(sc.order[1:], 2):
        test = tests.get((first, g), {})
        result[f"第{i}组名"] = model.GROUPS[g] if sc.first else None
        result[f"领先第{i}位_百分点"] = round(100*(shares[first]-shares[g]), 5) if sc.first else None
        result[f"第{i}位_P"] = test.get("raw")
        result[f"第{i}位_HolmP"] = test.get("adj")
    flags = []
    pending = result["补充判读"] == "待判"
    gap = (shares[first] - shares[sc.order[1]]) if sc.first else None
    if pending and result["说明"] == "多组接近，归类覆盖不足":
        flags.append("A")
    if pending and gap is not None and gap <= shares["U"] + 1e-9:
        flags.append("B")
    if sc.changes:
        flags.append("C")
    if not sc.first:
        flags.append("D")
    if result["补充判读"] == "首位倾向":
        flags.append("E")
    result["标注"] = " ".join(flags)
    result["主因"] = {"多组接近，归类覆盖不足": "A", "未归类占比足以抵消领先幅度": "B",
                    "首位随编码改变": "C"}.get(result["说明"], "")
    return result


def marked(review):
    return " [" + review["标注"] + "]" if review["标注"] else ""


def summarize(key, level, units, pooled, mass, weight, reviews):
    mode = "配对质量" if mass else "个体数"
    weights = {"area": "采样面积", "equal": "等权", "amount": mode}
    w = weights_for(units, mass, weight)
    total = sum(w)
    labels = Counter()
    single = Counter()
    notes = []
    for u, r, v in zip(units, reviews, w):
        label = r["原判定"].split("（")[0]
        labels[label] += v
        if label.startswith(("生产耦合", "碎屑利用型", "捕食／食腐主导", "悬浮颗粒转移型", "杂食主导")):
            single[label] += v
        share = f"{v/total:.1%}" if total else "无权重"
        text = label if label != "混合／待判" else r["补充判读"] + " · " + r["说明"]
        text += marked(r)
        notes.append(f'{r["单元"]}  {text}  |  {share} · n={u["total_count"]} · {u["grams"]:.4g} g')
    composition = "、".join(f"{k} {v/total:.1%}" for k, v in labels.most_common()) if total else "总权重为零"
    idx = index(units, mass, weight) or {}
    local = [u["habitat"] for u in units if u["samples"] > 1 and u["bpc_status"] == "兼具底床再搬运潜力"]
    ref = reviews[-1]
    return dict(区域=key[0], 日期=key[1], 站位=key[2], 尺度=level, 口径=mode, 权重=weights[weight],
                功能完整性指数=idx.get("score"), 样点间互补倍数=idx.get("beta"), 均匀度=idx.get("even"),
                检出功能组数=idx.get("rich"), 有效功能数=idx.get("effective"),
                有效归类权重占比=idx.get("coverage", 0 if total else None), 有效点数=idx.get("valid", 0),
                总点数=len(units), 主导类型数=len(single), 单一主导权重=sum(single.values())/total if total else None,
                整站间接推断占比=ref["间接推断占比"], 组合=composition, 样点分工="\n".join(notes), 整站合并=ref["原判定"], 整站标注=ref["标注"],
                合并补充=ref["补充判读"]+" · "+ref["说明"] if ref["说明"] else "",
                局部再搬运潜力="、".join(local), 整站BPc=pooled["bpc_status"], 缺称重个体=pooled["missing"],
                **dict(zip(("捕食食腐", "悬浮转移", "碎屑利用", "生产耦合", "杂食"), idx.get("shares", [None]*5))))


CHECK = "核名或复核鉴定"
SEARCH = "补查食性文献"
SPLIT = ("鉴定待核占比", "食性待查占比")
RANK_FIELDS = ["区域", "日期", "站位", "口径", "排名", "原名", "学名", "推断原因", "优先工作",
               "证据层级", "贡献量", "单位", "整站总量", "间接推断总量", "占整站", "占间接推断",
               "样点分布", "样方分布", "模型实际权重", "参考对象", "来源"]


def priority(scientific, source):
    """Triage by resolved identity, never by the rank of the borrowed diet alone."""
    if source == "reviewed_candidate" or not scientific:
        return CHECK, "名称或分类归属待核"
    name = re.sub(r"\s+\([A-Z][a-z]+\)", "", scientific.strip())
    tokens = name.lower().replace(".", " ").split()
    if any(t in {"sp", "spp", "indet", "cf", "aff", "nr", "larva", "larvae"} for t in tokens) or "?" in name:
        return CHECK, "鉴定未到种或种名存疑"
    if re.match(r"^[A-Z][a-z-]+\s+[a-z][a-z-]+(?:\s|$)", name):
        return SEARCH, "已解析种名，当前采用间接食性依据"
    return CHECK, "未解析到确定种名"


def split_amounts(amounts, catalogue):
    totals = Counter()
    for block in amounts:
        totals.update(block)
    total = sum(sum(v.values()) for v in amounts)
    ranked = sorted(((t, x) for t, x in totals.items() if x > 0 and catalogue[t]["优先工作"]),
                    key=lambda pair: (-pair[1], pair[0]))
    check = sum(x for t, x in ranked if catalogue[t]["优先工作"] == CHECK)
    search = sum(x for t, x in ranked if catalogue[t]["优先工作"] == SEARCH)
    return total, ranked, check, search


def build(model, args, samples, counts, masses, points, traits, rules, rows, observations, sources, original, diets, matched, aliases):
    out = args.report_dir
    out.mkdir(parents=True, exist_ok=True)
    grouped = defaultdict(list)
    for row in rows:
        k = tuple(row[f] for f in model.UNIT)
        grouped[k[:3]].append(k)
    stations, combined, indices, reviews, audit = [], {}, [], [], []
    lookup = {tuple(r[f] for f in model.UNIT): r for r in rows}
    def describe(weights):
        return "、".join(f"{model.GROUPS[g]} {v:.2%}" for g, v in weights.items() if v)

    inputs = {}
    for t in (model.read_csv(args.traits, ()) if args.traits else ()):
        name = t.get("taxon") or t.get("scientific_name")
        if name:
            inputs.setdefault(aliases.get(name, name), t)
    by_scientific = {t["scientific_name"]: t for t in inputs.values() if t.get("scientific_name")}
    catalogue = {}
    contributions = []
    for key, keys in grouped.items():
        if len(keys) > 1 and any(not k[3] for k in keys):
            raise ValueError(f"{key} 站内混用空白和具名 habitat，请统一样点层级")
        area, n, mass = {}, Counter(), {}
        for k in keys:
            area.update({(k[3], sample): a for sample, a in samples[k].items()})
            n.update(counts[k])
            for t, pair in masses[k].items():
                mass[t] = tuple(a+b for a, b in zip(mass.get(t, (0, 0., 0.)), pair))
            for name, count in counts[k].items():
                info = observations[name]
                source = sources[name]
                record = diets[info.scientific_name.casefold()][2] if source == "species_evidence" else {}
                weights = traits[name][0] if name in traits else {"U": 1}
                ref = matched.get(name, {})
                t = inputs.get(name, by_scientific.get(info.scientific_name, {}))
                proposed = ref.get("group", "")
                effective = model.group_counts({name: 1}, traits, rules.get("bivalve_feeding_weights"),
                                               bivalve_overrides=rules.get("bivalve_feeding_overrides"))
                actual = {g: sum(v.values()) for g, v in effective.items()}
                klass = info.taxon_class or ref.get("candidate_class", "")
                broad = ref.get("broad") or {"Hydrozoa": "水螅类", "Hexacorallia": "六放珊瑚类",
                         "Octocorallia": "八放珊瑚类", "Holothuroidea": "海参类", "Polychaeta": "多毛类", "Gastropoda": "腹足类", "Bivalvia": "双壳类",
                         "Insecta": "昆虫类", "Teleostei": "硬骨鱼类", "Malacostraca": "软甲类",
                         "Clitellata": "环带类", "Palaeonemertea": "纽虫类", "Pilidiophora": "纽虫类",
                         "Thecostraca": "鞘甲类"}.get(klass, klass)
                meta = {"原名": name, "分类大类": broad, "候选科": ref.get("candidate_family", ""),
                        "间接推断": "是" if source in model.INFERRED else "",
                        "学名": info.scientific_name, "纲": info.taxon_class, "科": info.family,
                        "属": info.genus, "原编码": describe(original.get(name, {})) or "无同名行",
                        "当前编码": describe(weights), "模型实际权重": describe(actual), "依据": source,
                        "证据层级": ref.get("rank", "种" if record else "未核"),
                        "参考对象": ref.get("ref") or (info.scientific_name if record else t.get("摄食参照名", "")),
                        "摄食方式": ref.get("mode") or record.get("mode", ""),
                        "建议组": describe(ref["weights"]) if ref.get("weights") else model.GROUPS.get(proposed, ""),
                        "备注": ref.get("note") or record.get("note", ""),
                        "来源": ref.get("url") or record.get("source") or t.get("摄食来源", ""),
                        "原库参考编号": t.get("摄食原库参考编号", ""), "原表来源": t.get("摄食来源", ""),
                        "原表说明": t.get("摄食说明", "")}
                action, reason = priority(info.scientific_name, source) if source in model.INFERRED else ("", "")
                meta.update(推断原因=reason, 优先工作=action)
                if action:
                    meta["证据层级"] = {"genus_prior": "属", "family_prior": "科"}.get(source, meta["证据层级"])
                catalogue[name] = meta
                audit.append(dict(区域=k[0], 日期=k[1], 站位=k[2], 样点=k[3], 个体数=count,
                                  缺称重=count-masses[k].get(name, (0,))[0], **meta))
        station_key = (*key, "")
        combined[station_key] = n
        source = lookup[keys[0]]["algal_food_source"] if len(keys) == 1 else ""
        stations.append(model.diagnose(station_key, area, n, mass, traits, rules, source))
    model.rank_bpc(stations, rules)
    model.add_audit(stations, combined, observations, traits, sources)
    save(out / "stations.csv", stations)
    for (key, keys), station in zip(grouped.items(), stations):
        parts = {k: [points[(*k, s)] for s in samples[k]] for k in keys}
        blocks = [b for sub in parts.values() for b in sub]
        if keys[0][3]:
            level = "样点／分带"
            units = [lookup[k].copy() for k in keys]
            subsets = list(parts.values())
        else:
            level = "重复样方（探索）"
            units = []
            subsets = [[b] for b in blocks]
            for (name, area), (c, _, pairs) in zip(samples[keys[0]].items(), blocks):
                units.append(model.diagnose((*key, name), {name: area}, c, pairs, traits, rules, ""))
        quadrats = [(k[3], sample, points[(*k, sample)]) for k in keys for sample in samples[k]]
        for mass in (False, True):
            current = []
            for u, sub in zip([*units, station], [*subsets, blocks]):
                u["grams"] = sum(sum(b[1].values()) for b in sub)
                u["missing"] = u["total_count"] - sum(pair[0] for b in sub for pair in b[2].values())
                amounts = [b[int(mass)] for b in sub]
                total, ranked, check, search = split_amounts(amounts, catalogue)
                inferred = sum(x for v in amounts for t, x in v.items() if sources[t] in model.INFERRED)
                if u is station:
                    station_ranked = ranked
                    station_inferred = inferred
                    for rank, (name, x) in enumerate(ranked, 1):
                        meta = catalogue[name]
                        dist = [(unit["habitat"], sum(b[int(mass)].get(name, 0) for b in subset))
                                for unit, subset in zip(units, subsets)]
                        dist.sort(key=lambda pair: -pair[1])
                        plots = [(h, sample, block[int(mass)].get(name, 0)) for h, sample, block in quadrats]
                        plots.sort(key=lambda item: -item[2])
                        contributions.append(dict(
                            区域=key[0], 日期=key[1], 站位=key[2], 口径="配对质量" if mass else "个体数",
                            排名=rank, 贡献量=x, 单位="g" if mass else "个体", 整站总量=total,
                            间接推断总量=inferred, 占整站=x/total, 占间接推断=x/inferred,
                            样方分布="、".join(f"{h + '/' if h else ''}{sample} {v:.10g}"
                                          for h, sample, v in plots if v),
                            样点分布="、".join(f"{h} {v:.10g}" for h, v in dist if v),
                            **{f: meta[f] for f in RANK_FIELDS if f in meta}))
                current.append(review(model, u, amounts, traits, rules, mass,
                                      "整站" if u is station else level, u["habitat"] or "整站"))
                current[-1]["间接推断占比"] = inferred / total if total else None
                current[-1].update({k: x/total if total else None for k, x in zip(SPLIT, (check, search))})
            reviews.extend(current)
            for weight in ("area", "equal", "amount"):
                indices.append(summarize(key, level, units, station, mass, weight, current))
                indices[-1].update({"整站"+k: current[-1][k] for k in SPLIT})
                indices[-1].update(首要间接推断类群=station_ranked[0][0] if station_ranked else "",
                                   首要类群占间接推断=station_ranked[0][1]/station_inferred if station_ranked else None,
                                   优先工作=catalogue[station_ranked[0][0]]["优先工作"] if station_ranked else "")
    save(out / "contributions.csv", contributions, RANK_FIELDS)
    save(out / "review.csv", reviews)
    save(out / "index.csv", indices)
    fields = ["原名", "分类大类", "候选科", "间接推断", "学名", "纲", "科", "属", "原编码",
              "当前编码", "模型实际权重", "依据", "证据层级", "参考对象", "摄食方式", "建议组",
              "备注", "来源", "原库参考编号", "原表来源", "原表说明", "推断原因", "优先工作"]
    save(out / "encoding.csv", audit, ["区域", "日期", "站位", "样点", "个体数", "缺称重"] + fields)
    save(out / "evidence.csv", [catalogue[k] for k in sorted(catalogue)], fields)
    template = Path(__file__).with_name("report.html").read_text("utf-8-sig")
    fields = ["区域", "日期", "站位", "层级", "单元", "口径", "标注", "主因", "归类覆盖", "未归类",
              "领先第2位_百分点", "首位", "编码敏感", "补充判读", "说明", "检验", "样方数"]
    payload = {"contributions": [{k: v for k, v in c.items() if k != "来源"} for c in contributions],
               "rows": indices, "notes": [{f: r[f] for f in fields} for r in reviews if r["标注"]],
               "coverage": rules["compound_coverage"], "gap": rules["dominant_gap"]}
    data = json.dumps(payload, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
    (out / "index.html").write_text(template.replace("/*DATA*/", data).replace("<!--MODE-->", {
        "literature": "文献优先 · 含间接推断", "species": "仅种级修正", "input": "未应用参考表修正"
    }[args.reference_mode]), "utf8")
