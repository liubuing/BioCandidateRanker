"""Summarize acquired candidates and frozen-version reference homology prescreen."""
import hashlib
import json
import re

from acquire_public_kinetics import OUT, ROOT


def fasta(path):
    sequences = {}
    name = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            sequences[name] = ""
        elif name:
            sequences[name] += line.strip()
    return sequences


def main():
    screen = json.loads((OUT / "brenda-screen.json").read_text(encoding="utf-8"))
    references = json.loads((OUT / "reference-enrichment.json").read_text(encoding="utf-8"))
    queries = fasta(OUT / "reference-queries.fasta")
    target = ROOT / "artifacts/homology-wsl-v3/unique_proteins.fasta"
    target_hash = hashlib.sha256(target.read_bytes()).hexdigest()
    if target_hash != "69cbc91b88b69f7d4e8fe97f55d7ab157d7c438795989cd6a18fdb0ce28ab2f9":
        raise ValueError("development reference identity changed")
    target_sequences = set(fasta(target).values())
    exact_hits = sorted(a for a, seq in queries.items() if seq in target_sequences)
    hits_path = OUT / "reference-homology-hits.tsv"
    log = (OUT / "homology-search.log").read_text(encoding="utf-8")
    version = re.search(r"MMseqs Version:\s+(\S+)", log)[1]
    if version != "5d152c612b6ad2a56f657b7a02c127eceaea2a75":
        raise ValueError("MMseqs version mismatch")
    hit_rows = [line.split("\t") for line in hits_path.read_text().splitlines()]
    hit_queries = {r[0] for r in hit_rows}
    if not hit_queries <= set(queries):
        raise ValueError("unknown query in homology output")
    no_hit = sorted(set(queries) - hit_queries)
    priority = []
    for line in (OUT / "brenda-recent-candidates.jsonl").read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        accessions = {a for p in row["protein_metadata"] for a in p.get("accessions", [])}
        if row["scalar_positive_value"] and accessions and accessions <= set(no_hit):
            priority.append({"candidate_id": row["candidate_id"], "ec": row["ec"],
                             "reference_accessions": sorted(accessions),
                             "substrate_name": row["substrate_name"],
                             "references": row["recent_references"],
                             "status": "reference_no_hit_only_exact_construct_and_assay_unresolved"})
    (OUT / "priority-reference-no-hit.json").write_text(json.dumps(priority, ensure_ascii=False,
                                                                 indent=2), encoding="utf-8")
    result = {"brenda_counts": screen["counts"],
              "reference_metadata": {k: references[k] for k in (
                  "pmids_requested", "pmids_resolved", "dois_resolved",
                  "existing_pool_source_groups", "new_source_groups_with_doi")},
              "validated_reference_sequences": len(queries),
              "exact_development_reference_hits": len(exact_hits),
              "exact_hit_accessions": exact_hits, "development_target_sha256": target_hash,
              "mmseqs_status": "reference_prescreen_completed",
              "mmseqs_environment": "Ubuntu-24.04-D", "mmseqs_version": version,
              "mmseqs_parameters": {"min_identity": 0.3, "coverage": 0.8, "coverage_mode": 0,
                                    "sensitivity": 7.5, "threads": 2},
              "homology_hit_rows": len(hit_rows), "reference_queries_with_hits": len(hit_queries),
              "reference_queries_without_hits": len(no_hit),
              "no_hit_accessions": no_hit, "priority_annotation_candidates": len(priority),
              "homology_hits_sha256": hashlib.sha256(hits_path.read_bytes()).hexdigest(),
              "strenda": json.loads((OUT / "strenda-index.json").read_text(encoding="utf-8")),
              "newly_admitted_records": 0, "new_global_families": None,
              "predictions_run": False,
              "claim_boundary": "All outputs are discovery/pre-screen candidates. References are not exact assay constructs. No exact match does not imply no homology.",
              "next_steps": ["Review priority-reference-no-hit.json; no-hit reference is not exact assay-construct verification",
                             "Review source measurement provenance, construct identity and defined substrate scope for surviving source groups",
                             "Resolve 25 missing or invalid UniProt accessions without inventing sequences"]}
    (OUT / "closeout.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    text = ["# 公开数据库候选获取首轮结果", "", "日期：2026-11-18。未改变正式数据池，未运行预测。", "",
            "BRENDA 2026.1 官方压缩包：83,199,492 字节。全部周转数注释 89,524 项；近期引用候选 1,345 项；可解析正单值 1,337 项。",
            "近期引用候选覆盖 270 个文献组、229 个 EC 类别；注释不等于独立测量，EC 不等于全局同源家族。",
            "252 个 PubMed ID 已解析；取得 251 个 DOI，其中 1 个文献组与现有池来源 DOI 重复，250 个不重复。其余未解析来源仍待核。",
            f"请求 199 个 UniProt accession，校验得到 174 条参考序列；其中 {len(exact_hits)} 条与开发集序列完全相同。参考序列不是已证实的实验构建。",
            "STRENDA 空白查询提交后返回首屏 25 条，表格总条目数 134；仅获取首屏元数据，未冒充完整动力学表。", "",
            "## 参考序列同源预筛", "",
            f"已在 Ubuntu-24.04-D 中运行固定版本 MMseqs2：30% 一致性、80% 覆盖率、coverage mode 0。174 条参考序列中，{len(hit_queries)} 条有命中，{len(no_hit)} 条未发现合格命中。{len(priority)} 个正单值注释项进入优先原始证据审查。",
            "未命中仅针对参考序列，不等于实验构建合格，没有产生新家族数。", "", "## 尚未完成", "",
            "仍须核对构建、实验测量、底物、单位、重复、原文日期与来源许可；本轮新增接受为 0。", "",
            "## 下一步", "", "针对优先候选做实际构建、底物、测量及重复核验，通过后再筛查完整实验构建。没有新证据不重复处理旧缺口。",
            "原始下载、API 回执、近期候选 JSONL、文献富集、参考 FASTA 和精确重叠列表均在本目录。",
            "后续逐项处置见 [第二轮核验](SOURCE_REVIEW_CN.md) 和 source-review.json；本文件保留首轮获取口径。"]
    (OUT / "REPORT_CN.md").write_text("\n\n".join(text) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k not in (
        "strenda", "exact_hit_accessions", "next_steps")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
