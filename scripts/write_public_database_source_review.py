"""Bind source-review dispositions to all 408 priority annotations without changing the pool."""
import hashlib
import json
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

from acquire_public_kinetics import OUT

REVIEWS = {
    "36731794": {
        "pmcid": "PMC10011514", "label": "小麦叶绿素酶",
        "status": "held_construct_identity_and_assay_semantics",
        "findings": [
            "纯化章节描述了标签切除及末端截短，动力学章节却描述带 His 标签的样品；UniProt 参考序列不能确定最终实测蛋白链。",
            "测定使用两分钟终点；仍需核实该时间窗对各变体是否符合初速测定要求。",
            "文章许可为 CC BY-NC-ND，BRENDA 发布许可为 CC BY 4.0；两者许可范围分别保留，不从数据库许可推导文章图表或附件的使用权限。"
        ],
        "sections": ["Purification of chlorophyllase", "Colorimetric assay experiments"],
        "next_evidence": "明确实测样品对应的纯化构建、完整末端与切割残基，并补齐初速依据；不自行推定标签是否保留。"
    },
    "38456185": {
        "pmcid": "PMC10917881", "label": "Rhizobium etli L-天冬酰胺酶",
        "status": "held_condition_provenance_and_exact_construct",
        "findings": [
            "表 2、表 3 给出直接 ITC 拟合的 kcat，并注明重复及误差；表 3 重用的 WT Tris 条件不能算作新增测量。",
            "BRENDA 的 ReAV WT 锌条件注释为 0.025 mM，表 2 给出 2.5 微摩尔；两者相差十倍。",
            "原文方法中变体的锌浓度为 5 或 10 微摩尔，BRENDA 对应注释为 0.001 mM，存在冲突。",
            "方法与表 2 图注对两种同工酶最适锌浓度的分配也相反；保留原文内部冲突，不擅自选定其一。",
            "论文描述了切除标签的 pET151D 产物，但确切末端残基仍须查阅其引用的构建记录。"
        ],
        "sections": ["4.1 Protein preparation", "4.6 Determination of the kinetic parameters"],
        "next_evidence": "从所引构建记录核实最终完整蛋白链；锌条件相关行在条件冲突解决前保持暂挂。"
    },
    "36793440": {
        "pmcid": "PMC9922994", "label": "Pseudomonas putida 苏氨酸醛缩酶",
        "status": "held_varied_substrate_and_cosubstrate_semantics",
        "findings": [
            "表 1 报告 WT 及变体的 kcat；方法中变化的是甘氨酸浓度，而 BRENDA 注释把数值关联到醛类共底物。",
            "测量应保留实际变化底物和固定共底物条件；所查方法尚未提供固定醛类共底物已饱和的依据。",
            "构建使用 pET28a 并经过亲和纯化，最终标签及连接肽组成仍待核实。"
        ],
        "sections": ["Construction of recombinant strain with", "Enzyme assay and kinetic determination",
                     "HTS of the mutant library by DNPH screening method"],
        "next_evidence": "在标准化标签前核实底物归属、固定共底物饱和条件和完整实验构建。"
    },
    "36698977": {
        "pmcid": "PMC9860158", "label": "谷氨酸棒杆菌淀粉麦芽糖酶", "reviewed_on": "2026-11-19",
        "status": "held_source_rights_and_substrate_assignment",
        "findings": [
            "表 2 包含三种反应各五行；淀粉转糖基化及环化的十项涉及聚合淀粉，不符合单一定义底物要求。",
            "其余五项歧化反应实际变化底物为麦芽三糖，BRENDA 却标注淀粉；不得将十五项一律排除为聚合底物，也不能直接沿用数据库标签。",
            "原文方法明确 WT pH 6.0、变体 pH 6.5，数据库统一标注 pH 6.0；部分构建带标签，部分不带。",
            "文章许可 CC BY-NC-ND；尚无独立 CC0/CC BY 测量表授权。BRENDA 许可不能自动满足来源级再发布门槛。"
        ],
        "sections": ["Plasmid constructions and mutagenesis", "Protein expression and purification", "Analysis of kinetic parameters"],
        "next_evidence": "聚合底物十项按协议排除；麦芽三糖五项须补来源级权利、实测构建、初速依据并更正底物和 pH。"
    },
    "37659723": {
        "pmcid": "PMC10520873", "label": "植物 PAT1 磷酸核糖转移酶", "reviewed_on": "2026-11-19",
        "status": "held_exact_construct_and_fixed_cosubstrate_evidence",
        "findings": [
            "文章 CC BY 4.0；表 1 至 4 可追溯提取 20 行，其中表 3/4 的 WT 行明确重复表 1/2；得到 18 项待核原文测量候选，不能与七个 BRENDA 注释相加。",
            "原文 kcat 单位为 min^-1，暂存时除以 60 转为 s^-1；保留原值、标准误与表格单元定位。",
            "方法明确初速拟合、pH 7.4、30 摄氏度、固定 PRPP 1 mM，但未提供其饱和性依据；纯化保留 His 标签，完整实测链及连接肽仍待确认。",
            "已读取公开附件 mmc1.docx 的文字与表格；附件提供变体引物及短活性位点比对，不提供完整实验构建。"
        ],
        "sections": ["PAT1 protein expression and purification", "Steady-state kinetic analysis of wild-type and mutant PAT1 enzymes"],
        "next_evidence": "18 项独立于正式池暂存于 pat1-primary-staging.json；补固定共底物饱和性与完整构建后再做结构标识和最终同源审计。"
    },
    "37060572": {
        "pmcid": "PMC10127264", "label": "人 DJ-1 乙二醛酶", "reviewed_on": "2026-11-19",
        "status": "held_source_rights_and_kinetic_semantics",
        "findings": [
            "原文 CC BY-NC，尚无符合冻结协议的独立测量表许可。",
            "方法默认 pH 7.0，数据库对应注释为 pH 7.5；须保留差异，不能静默覆盖。",
            "表 1 将 ITC、NMR、不同温度及甲基乙二醛混合物拟合分开；NMR 的 0.109 和 0.101 s^-1 为 25 摄氏度，数据库标注 35 摄氏度。",
            "方法说明拟合针对总甲基乙二醛浓度，不能把加合物直接当成独立纯底物。苯基乙二醛项仍需附件逐项核验；未声称本轮读过其附件。"
        ],
        "sections": ["Preparation of DJ‐1 proteins and chemical stock solutions", "Kinetic analyses of MG catalysis by 1D NMR"],
        "next_evidence": "先取得来源级许可并区分总底物、加合物与测定方法，再补实测蛋白构建和未核附件证据。"
    },
    "38863949": {
        "pmcid": "PMC11163329", "label": "纤维糊精磷酸化酶", "reviewed_on": "2026-11-19",
        "status": "held_source_rights_and_exact_construct",
        "findings": [
            "表 1 两项 kcat 与数据库数值对应；方法明确变化的是纤维二糖、固定 αG1P 10 mM，37 摄氏度、pH 7.5。表题称为表观参数，固定共底物饱和性未确认。",
            "原文明确 WT 存在 N 端残基改变，变体另有不同构建和 C 端标签；不能把两项都等同于 UniProt 原生序列。",
            "文章许可 CC BY-NC，尚无符合冻结协议的独立测量表授权。"
        ],
        "sections": ["Enzyme preparation.", "Activity and stability assays."],
        "section_ids": ["sec5", "sec6"],
        "next_evidence": "补来源级许可、各自完整实测构建及固定共底物饱和性；不因数据库数值一致而自动接受。"
    },
    "39239753": {
        "pmcid": "PMC11776370", "label": "GH20 糖苷水解酶", "reviewed_on": "2026-11-19",
        "status": "held_source_rights_and_exact_construct",
        "findings": [
            "原文 CC BY-NC-ND，尚无符合冻结协议的独立测量表授权。表 3/6 的拟合 kcat 与表 1/2/4/5 的固定浓度水解活性必须分开。",
            "方法说明初速取自底物消耗低于 5% 的时间段，并区分 Michaelis-Menten 拟合与未达饱和时只报告表观 kcat/Km 的情形。",
            "表 6 对 PafeGH20 的饱和性描述与部分列出的拟合参数需进一步核实；不因可解析正数而自动接受。",
            "不同酶有信号肽及 C 端截短、部分另行切除标签；UniProt 参考序列不能替代各自的完整实测链。"
        ],
        "sections": ["Enzyme Expression and Purification", "Enzyme Characterization"],
        "next_evidence": "先补来源级测量表许可，再逐酶核对末端、饱和性及表格条件；未重复收录固定浓度活性作为 kcat。"
    },
    "37082214": {
        "pmcid": "PMC10110983", "label": "大肠杆菌 NADH 焦磷酸酶", "reviewed_on": "2026-11-19",
        "status": "held_reference_identity_and_initial_rate_evidence",
        "findings": [
            "原文 CC BY 4.0；表 1 四项 kcat 与数据库值一致，已单独暂存并保留原表位置，未增加正式记录。",
            "正文使用 GenBank NEY29540.1，数据库关联 P32664；两者不能未经核实视为同一实测构建，原参考序列无命中预筛不能替代最终审计。",
            "测定包含碱性磷酸酶偶联及十五分钟终点，动力学章节仅注明底物浓度范围；仍需确认初速时间窗、偶联非限速性与拟合依据。",
            "已读取附件 Table1.DOCX 的文字和表格；其中有引物、局部序列比对及电泳图注，没有完整实测链或原始动力学拟合数据。未声称完成图片的视觉核验。"
        ],
        "sections": ["2.1 Materials", "2.3 NADH pyrophosphatase assay", "2.5 Protein expression, purification of EcNudc and mutant, and kinetic parameter analysis"],
        "next_evidence": "四项暂存于 nudc-primary-staging.json；需原始拟合/速率证据和确切实测链，之后再做结构和同源审计。"
    },
    "38582930": {
        "pmcid": "PMC10998830", "label": "ATP 磷酸核糖转移酶", "reviewed_on": "2026-11-19",
        "status": "held_holoenzyme_identity_and_construct",
        "findings": [
            "原文 CC BY 4.0，方法明确正向初速测量及固定共底物处于饱和条件。表 1 未标记样品的 2.95 s^-1 对应异源复合酶。",
            "BRENDA 把同一 2.95 s^-1 同时关联 ATP 和正向产物 PRATP；产物注释不代表第二次独立底物测量，应排除其底物归属。",
            "参考条目关联两个不同亚基 accession；实测复合酶组成、浓度分母和完整构建须保留，不能任选一个序列表示复合酶。",
            "本轮未逐项读取附件中的同位素标记参数，不将标记条件扩增为普通序列标签。"
        ],
        "sections": ["General assay for enzyme activity under steady-state conditions", "Substrate saturation curves for AbATPPRT at 5 and 25"],
        "next_evidence": "核实完整复合酶身份及浓度口径；两个数据库注释不得相加为独立测量。"
    },
    "39826527": {
        "pmcid": "PMC11863989", "label": "PA2271 乙酰转移酶测量口径", "reviewed_on": "2026-11-19",
        "status": "excluded_nonsaturating_activity_as_kcat",
        "findings": [
            "原文结果明确说明最高至 10 mM 底物仍未达饱和，不能可靠拟合 kcat/Km；表 2 用最高测试浓度的活性列出估计周转数。",
            "数据库把表中 12.6 min^-1 换算为 0.21 s^-1；换算本身一致，但不能使非饱和条件的活性变成合格的绝对 kcat。",
            "原文许可为 CC BY-NC-ND；另无符合协议的测量表授权。"
        ],
        "sections": ["Enzyme kinetics", "PA2271 exhibits low activity and apparent affinity for spermidine"], "section_ids": ["S13", "S21"],
        "next_evidence": "当前注释按端点不符合协议排除；只有新增可可靠拟合的直接测量及许可证据才重启。"
    },
    "37833340": {
        "pmcid": "PMC10576002", "label": "TsaGH11 木聚糖酶", "reviewed_on": "2026-11-19",
        "status": "excluded_polymeric_substrate",
        "findings": [
            "文章 CC BY 4.0；表 1 的本研究测量使用山毛榉木聚糖，方法按 mg/mL 变化混合聚合底物，不符合单一定义结构底物门槛。",
            "比较表中其他酶行来自旧论文，不能按本篇发布日期当成新测量。",
            "原文使用 I3VTR8 并移除信号肽、切除标签，数据库参考为 P36917；若将来有符合底物门槛的新测量，仍须重核构建及同源性。"
        ],
        "sections": ["Expression and purification of TsaGH11", "Enzyme kinetics"],
        "next_evidence": "当前聚合底物注释排除，不继续补齐不能解决底物门槛的附件。"
    }
}

STATUS_CN = {
    "before_temporal_cutoff": "首发日期早于门槛",
    "primary_evidence_review_pending": "待原文审查",
    "held_construct_identity_and_assay_semantics": "暂挂：实验构建及速率测量依据待核",
    "held_varied_substrate_and_cosubstrate_semantics": "暂挂：变化底物及共底物饱和条件待核",
    "citation_identity_conflict": "暂挂：引用指向不同论文",
    "held_condition_provenance_and_exact_construct": "暂挂：测定条件冲突及实验构建待核",
    "citation_unresolved": "暂挂：引用未解析",
    "excluded_polymeric_substrate": "排除：聚合底物不符合协议",
    "held_source_rights_and_substrate_assignment": "暂挂：来源权利及底物归属",
    "held_exact_construct_and_fixed_cosubstrate_evidence": "暂挂：完整构建及固定共底物依据",
    "held_source_rights_and_kinetic_semantics": "暂挂：来源权利及动力学含义",
    "held_source_rights_and_exact_construct": "暂挂：来源权利及完整构建",
    "held_reference_identity_and_initial_rate_evidence": "暂挂：参考身份及初速测量依据",
    "held_holoenzyme_identity_and_construct": "暂挂：复合酶身份及构建",
    "excluded_nonsaturating_activity_as_kcat": "排除：非饱和活性不能作为 kcat",
    "excluded_product_substrate_assignment": "排除：正向产物被关联为底物",
}


def main():
    report = json.loads((OUT / "citation-review.json").read_text(encoding="utf-8"))
    full_rows = {r["candidate_id"]: r for r in (
        json.loads(line) for line in (OUT / "brenda-recent-candidates.jsonl").read_text(
            encoding="utf-8").splitlines())}
    priority_ids = {r["candidate_id"] for r in json.loads(
        (OUT / "priority-reference-no-hit.json").read_text(encoding="utf-8"))}
    dispositions = {}
    source_reviews = []
    for group in report["source_groups"]:
        review = REVIEWS.get(group["key"])
        if review:
            source = OUT / (review["pmcid"] + "-primary.xml")
            xml = ET.parse(source).getroot()
            anchors = []
            for section in xml.findall(".//sec"):
                if review.get("section_ids") and section.get("id") not in review["section_ids"]:
                    continue
                title = "".join(section.find("title").itertext()) if section.find("title") is not None else ""
                if any(title.startswith(prefix) for prefix in review["sections"]):
                    anchors.append({"section_id": section.get("id"), "title": title})
            if len(anchors) != len(review["sections"]):
                raise ValueError("review evidence sections changed or are missing")
            source_reviews.append({**review, "annotation_ids": group["annotation_ids"],
                                   "annotation_count": group["annotation_count"],
                                   "source_file": source.name,
                                   "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                                   "evidence_anchors": anchors})
        for candidate in group["annotation_ids"]:
            if candidate in dispositions:
                raise ValueError("multi-source candidate needs an explicit combined disposition")
            status = review["status"] if review else group["metadata_status"]
            if group["key"] == "36698977" and "disproportionation" not in full_rows[candidate]["raw_annotation"]["comment"]:
                status = "excluded_polymeric_substrate"
            if candidate == "brenda-2026.1-2.4.2.17-turnover-26":
                status = "excluded_product_substrate_assignment"
            dispositions[candidate] = {"candidate_id": candidate, "source_key": group["key"], "status": status}
    if set(dispositions) != priority_ids:
        raise ValueError("priority annotation coverage mismatch")
    fingerprints = defaultdict(list)
    for candidate in sorted(priority_ids):
        row = full_rows[candidate]
        fingerprint = json.dumps({"raw": row["raw_annotation"], "proteins": row["protein_metadata"],
                                  "references": row["all_references"]}, sort_keys=True)
        fingerprints[fingerprint].append(candidate)
    duplicates = [ids for ids in fingerprints.values() if len(ids) > 1]
    pending = [group for group in report["source_groups"]
               if group["metadata_status"] == "primary_evidence_review_pending"
               and group["key"] not in REVIEWS]
    pending_ids = {candidate for group in pending for candidate in group["annotation_ids"]}
    if pending_ids != {candidate for candidate, row in dispositions.items()
                       if row["status"] == "primary_evidence_review_pending"}:
        raise ValueError("primary review queue and annotation dispositions disagree")
    (OUT / "primary-review-queue.json").write_text(json.dumps({
        "scope": "Unread sources only; held sources require new evidence before reopening",
        "source_group_count": len(pending), "annotation_count": len(pending_ids),
        "source_groups": pending}, ensure_ascii=False, indent=2), encoding="utf-8")
    output = {"scope": "Annotation dispositions; not independent measurement counts or new admissions",
              "annotation_count": len(dispositions),
              "status_counts": dict(Counter(r["status"] for r in dispositions.values())),
              "source_reviews": source_reviews, "dispositions": list(dispositions.values()),
              "pending_source_groups": len(pending),
              "identical_annotation_groups": duplicates,
              "newly_admitted_records": 0, "predictions_run": False,
              "source_reviewed_annotations": sum(r["annotation_count"] for r in source_reviews)}
    (OUT / "source-review.json").write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    lines = ["# BRENDA 候选原文核验", "", "更新：2026-11-19。本报告只覆盖 BRENDA 的 408 项候选；其中尚无新准入。未运行预测。", "",
             "另行完成的 STRENDA NAT16 新准入见 nat16-admission-receipt.json 及仓库 docs/PUBLIC_KINETICS_INTEGRATION_20261119_CN.md。", "",
             "408 个注释项归为 72 个文献组，已全部完成题名与首发日期的元数据分流。", "",
             "| 处置 | 注释项数 |", "|---|---:|"]
    lines += [f"| {STATUS_CN.get(status, status)} | {count} |" for status, count in output["status_counts"].items()]
    today_reviews = [r for r in source_reviews if r.get("reviewed_on") == "2026-11-19"]
    lines += ["", "6 个文献组的 19 项早于 2023 年；1 个文献组的 12 项 PMID 指错论文；"
              "3 个文献组的 24 项引用仍未解析。日期过滤采用首发日期，不用期刊卷期年份冒充首发日期。", "",
              f"累计实际核验 {len(source_reviews)} 篇原文的相关章节，覆盖 {output['source_reviewed_annotations']} 个注释项。2026-11-19 新核验 {len(today_reviews)} 篇、{sum(r['annotation_count'] for r in today_reviews)} 项。未声称已审完各篇全部附件。", ""]
    for review in source_reviews:
        lines += ["## " + review["label"], "",
                  f"原文：[Europe PMC](https://europepmc.org/articles/{review['pmcid']})；本地 XML 的 SHA256 与章节定位见 source-review.json。", "",
                  *["- " + x for x in review["findings"]], "",
                  "下一项必要证据：" + review["next_evidence"], ""]
    lines += [f"下一批原文队列：{len(pending)} 个文献组、{len(pending_ids)} 个注释项，见 primary-review-queue.json。",
              f"原始注释与蛋白、引用元数据完全相同的重复组：{len(duplicates)}；此检查不能排除跨表格、跨条件的测量重复。",
              "没有用注释项充当独立测量，没有把 WT 参考序列套用到全部变体。当前新增接受为 0。",
              "引用错误与原文条件冲突必须先解决；无新增证据时保留暂挂，不重复宣称审查完成。"]
    (OUT / "SOURCE_REVIEW_CN.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({k: output[k] for k in ["annotation_count", "status_counts",
                                           "source_reviewed_annotations", "newly_admitted_records"]}, indent=2))


if __name__ == "__main__":
    main()
