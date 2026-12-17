"""Turn the documented acceptance gates into per-record checks.

Every protocol in this project states its gates in prose; none of them had an
executable form, so nothing stopped a kcat computed from a Bradford total-protein
denominator or an unsaturated assay from entering a data file. This module is
that executable form. One evaluation yields the same check list for two
purposes:

* ``working`` — the record may train and score the versioned working model;
* ``protocol`` — the record also satisfies the formal protocol of its program
  (the frozen v2 temporal pool or the 10-HDA specialist draft).

A check carries a level (``pass``, ``warn``, ``fail``, ``not_run``) and a
``gates`` map saying which purposes it blocks. The working purpose is strict
exactly where a wrong value would become a wrong label (active-enzyme
denominator, saturation, initial-rate validity) and lenient where the gap is one
of evidence volume (number of batches, outlet, licence). The protocol purpose
is strict on everything its text names.

中文：把文档里的验收门槛变成逐条检查。一次评估同时服务两个用途：
working（可用于工作模型的打分与训练）与 protocol（同时满足该项目线的正式协议）。
凡会让数值变成错标签的门槛（活性酶分母、饱和、初速有效性）对两个用途都严格；
属于证据数量或发表层面的门槛（批次数、发表载体、许可）只对正式协议严格。
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any

LEVELS = ("pass", "warn", "fail", "not_run")
PURPOSES = ("working", "protocol")
CANONICAL_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")
#: Exclusion reason codes: the six named by the 10-HDA protocol plus the ones
#: this module needs. Stored on every record so refusals can be counted.
REASON_CODES = (
    "license", "saturation_missing", "homology_hit", "construct_unresolved",
    "substrate_undefined", "condition_missing", "denominator_missing", "outlet_missing",
    "consumption_exceeded", "replicate_cv", "batch_cv", "campaign_mixed", "chain_unconfirmed",
    "duplicate_measurement", "intake_error", "value_invalid",
)
#: Working thresholds. The protocol thresholds come from each program.
WORKING = {
    "min_s_max_over_km": 5.0,
    "max_consumption_percent": 10.0,
    "min_timepoints": 4,
    "max_technical_cv_percent": 15.0,
    "max_batch_cv_percent": 25.0,
    "min_purity_percent": 90.0,
    "min_nonzero_points": 8,
}
_TITRATION_WORDS = ("titrat", "滴定", "active site", "active-site", "活性位点", "active enzyme",
                    "活性酶", "active fraction", "活性比例")
_TOTAL_PROTEIN_WORDS = ("bradford", "bca", "a280", "lowry", "biuret", "total protein", "总蛋白")
_CONFIRMED = {"confirmed", "confirm", "yes", "true", "确证", "已确证", "确认", "verified", "ok"}
_UNRESOLVED = {"unresolved", "unclear", "ambiguous", "mismatch", "failed", "no", "false",
               "未确证", "不确定", "不匹配", "失败"}
_NEGATIVE_STATUSES = {"inactive", "not_detected", "censored", "failed_expression",
                      "failed_purification", "condition_failed", "fit_failed", "未检出",
                      "失活", "删失", "表达失败", "纯化失败", "条件失败", "拟合失败"}
_CENSORED_STATUSES = {"not_detected", "censored", "未检出", "删失"}


@dataclass(frozen=True)
class Program:
    """One project line and the rules its protocol adds.

    中文：一条项目线及其协议附加的规则。
    """

    id: str
    name: str
    protocol: str
    protocol_status: str
    default_lane: str
    min_batches: int
    require_outlet: bool
    temporal_cutoff: str | None
    accept_licenses: tuple[str, ...]
    homology_hit_blocks_protocol: bool
    require_reaction: bool

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id, "name": self.name, "protocol": self.protocol,
            "protocol_status": self.protocol_status, "default_lane": self.default_lane,
            "min_batches": self.min_batches, "require_outlet": self.require_outlet,
            "temporal_cutoff": self.temporal_cutoff, "accept_licenses": list(self.accept_licenses),
            "homology_hit_blocks_protocol": self.homology_hit_blocks_protocol,
            "require_reaction": self.require_reaction,
        }


PROGRAMS: dict[str, Program] = {
    "temporal_pool": Program(
        id="temporal_pool",
        name="通用动力学池（v2 前瞻队列）",
        protocol="configs/temporal_absolute_kinetics_protocol_v2.json",
        protocol_status="frozen",
        default_lane="locked",
        min_batches=3,
        require_outlet=True,
        temporal_cutoff="2023-01-01",
        accept_licenses=("cc0", "cc0-1.0", "cc-by-4.0", "cc by 4.0", "cc-by", "cc by"),
        homology_hit_blocks_protocol=True,
        require_reaction=False,
    ),
    "hda_specialist": Program(
        id="hda_specialist",
        name="10-HDA 专精线（协议 0.2 草案）",
        protocol="configs/10hda_small_model_data_protocol.json",
        protocol_status="draft_unfrozen",
        default_lane="learning",
        min_batches=3,
        require_outlet=False,
        temporal_cutoff=None,
        accept_licenses=("cc0", "cc0-1.0", "cc-by-4.0", "cc by 4.0", "cc-by", "cc by",
                         "local_only_brenda_derived"),
        homology_hit_blocks_protocol=False,
        require_reaction=True,
    ),
}
LANES = ("learning", "locked")


@dataclass
class Check:
    """One gate as evaluated for one record.

    ``gates`` maps a purpose to true when this check blocks that purpose.

    中文：一条记录上单个门槛的评估结果。gates 标明该检查阻断了哪些用途。
    """

    id: str
    level: str
    message: str
    reason_code: str | None = None
    remedy: str | None = None
    gates: dict[str, bool] = field(default_factory=dict)
    details: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id, "level": self.level, "message": self.message,
            "reason_code": self.reason_code, "remedy": self.remedy,
            "gates": {purpose: True for purpose, blocked in self.gates.items() if blocked},
            "details": dict(self.details),
        }


def _pass(check_id: str, message: str, **details: Any) -> Check:
    return Check(check_id, "pass", message, details=details)


def _fail(check_id: str, message: str, reason: str, remedy: str, *,
          working: bool = True, protocol: bool = True, **details: Any) -> Check:
    return Check(check_id, "fail", message, reason, remedy,
                 {"working": working, "protocol": protocol}, details)


def _warn(check_id: str, message: str, remedy: str | None = None, reason: str | None = None,
          *, protocol: bool = False, **details: Any) -> Check:
    """A doubt that does not stop the working model (unless ``protocol`` gates it).

    中文：不阻断工作模型的疑点；protocol=True 时同时阻断正式协议。
    """
    return Check(check_id, "warn", message, reason, remedy, {"protocol": protocol}, details)


def _not_run(check_id: str, message: str, remedy: str, reason: str | None = None, *,
             protocol: bool = True, **details: Any) -> Check:
    return Check(check_id, "not_run", message, reason, remedy, {"protocol": protocol}, details)


def _text(record: dict[str, Any], name: str) -> str:
    value = record.get(name)
    return "" if value is None else str(value).strip()


def _lower(record: dict[str, Any], name: str) -> str:
    return _text(record, name).lower()


# --- classification helpers --------------------------------------------------


def canonical_smiles(smiles: str) -> str | None:
    """Return the canonical SMILES of a single-component structure, else ``None``.

    中文：返回单一组分结构的规范 SMILES，无法解析或多组分时返回 None。
    """
    from rdkit import Chem  # declared dependency of the package

    try:
        molecule = Chem.MolFromSmiles(smiles)
    except Exception:  # noqa: BLE001 - RDKit raises many types on malformed input
        return None
    if molecule is None or len(Chem.GetMolFrags(molecule)) != 1:
        return None
    return Chem.MolToSmiles(molecule)


def classify_denominator(text: str) -> str:
    """Classify how the enzyme concentration behind a kcat was obtained.

    中文：判定 kcat 所用酶浓度的来源：活性酶法、总蛋白法或未知。
    """
    lowered = text.lower()
    if any(word in lowered for word in _TITRATION_WORDS):
        return "active"
    if any(word in lowered for word in _TOTAL_PROTEIN_WORDS):
        return "total_protein"
    return "unknown"


def _parse_year(value: Any) -> int | None:
    match = re.search(r"(19|20)\d{2}", str(value or ""))
    return int(match.group(0)) if match else None


def _num(record: dict[str, Any], name: str) -> float | None:
    value = record.get(name)
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        return None
    return float(value)


def _num_or_computed(record: dict[str, Any], bundle: dict[str, Any], name: str) -> float | None:
    return _num(record, name) if _num(record, name) is not None else bundle["computed"].get(name)


def condition_key(record: dict[str, Any], smiles: str | None) -> str:
    """Identity of one measurement condition: what independent batches replicate.

    Two records are batches of the same condition when the program, construct
    sequence, substrate, pH, and temperature agree.

    中文：一个测定条件的身份：程序、序列、底物、pH、温度都相同的记录互为独立批次。
    """
    import hashlib
    import json

    payload = json.dumps([
        record.get("program"), record.get("sequence"), smiles,
        record.get("ph"), record.get("temperature_c"),
    ], ensure_ascii=False, sort_keys=True, default=str)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:32]


def campaign_conditions(record: dict[str, Any], smiles: str | None) -> tuple:
    """The parts that every record of one campaign must share.

    中文：同一 campaign 的所有记录必须一致的条件。
    """
    return (smiles, record.get("ph"), record.get("temperature_c"),
            _text(record, "readout"), _text(record, "buffer"), _text(record, "reaction"))


# --- individual gates --------------------------------------------------------


def _check_sequence(record: dict[str, Any]) -> Check:
    sequence = _text(record, "sequence")
    if not sequence:
        return _fail("sequence.exact", "缺少实际测活性的完整链序列", "construct_unresolved",
                     "填写上机那管蛋白的完整氨基酸序列（含保留的标签和成熟链边界）")
    odd = sorted(set(sequence) - CANONICAL_RESIDUES)
    if odd:
        return _fail("sequence.exact", f"序列含非标准残基 {''.join(odd)}，链身份不明确",
                     "construct_unresolved", "给出只含 20 种标准残基的实测链，或先解决该残基")
    return _pass("sequence.exact", f"序列为标准残基，长度 {len(sequence)}", length=len(sequence))


def _check_substrate(record: dict[str, Any]) -> tuple[Check, str | None]:
    smiles = canonical_smiles(_text(record, "substrate_smiles"))
    if smiles is None:
        cid = _text(record, "substrate_cid")
        return _fail(
            "substrate.defined", "底物没有一个可解析的单一化学结构", "substrate_undefined",
            f"填写底物的 SMILES（PubChem CID {cid} 可查到）" if cid else "填写底物的 SMILES",
        ), None
    if not _text(record, "substrate_name"):
        return _warn("substrate.defined", "底物结构可用，但缺少底物名称", "补充底物名称",
                     "substrate_undefined", protocol=True, smiles=smiles), smiles
    return _pass("substrate.defined", "底物为单一明确化合物", smiles=smiles), smiles


def _check_conditions(record: dict[str, Any], program: Program) -> list[Check]:
    checks: list[Check] = []
    ph = _num(record, "ph")
    temperature = _num(record, "temperature_c")
    if ph is None or not 0 <= ph <= 14:
        checks.append(_fail("assay.ph", "缺少有效的测定 pH", "condition_missing", "填写测定 pH（0–14）"))
    else:
        checks.append(_pass("assay.ph", f"pH {ph:g}"))
    if temperature is None or temperature <= -273.15:
        checks.append(_fail("assay.temperature", "缺少有效的测定温度", "condition_missing",
                            "填写测定温度（°C）"))
    else:
        checks.append(_pass("assay.temperature", f"{temperature:g} °C"))
    missing = [label for name, label in (("buffer", "缓冲液"), ("readout", "读出方式"))
               if not _text(record, name)]
    if missing:
        checks.append(_warn("assay.details", "缺少" + "、".join(missing), "补充这些测定条件",
                            "condition_missing", protocol=True, missing=missing))
    else:
        checks.append(_pass("assay.details", "缓冲液与读出方式齐全"))
    if program.require_reaction:
        if _text(record, "reaction"):
            checks.append(_pass("assay.reaction", "反应已声明"))
        else:
            checks.append(_fail("assay.reaction", "缺少反应声明", "condition_missing",
                                "填写该测定的反应（底物与产物方向）", working=False))
    return checks


def _check_identity(record: dict[str, Any], context: dict[str, Any]) -> Check:
    if context.get("duplicate"):
        return _fail("identity.unique", "同一 campaign 内已有相同的测量编号", "duplicate_measurement",
                     "换一个测量编号，或在原记录上追加批次")
    if not _text(record, "measurement_id"):
        return _fail("identity.unique", "缺少测量编号", "duplicate_measurement", "填写 measurement_id")
    return _pass("identity.unique", f"测量编号 {_text(record, 'measurement_id')}")


def _check_denominator(record: dict[str, Any]) -> Check:
    kind = classify_denominator(_text(record, "denominator_method"))
    active = _num(record, "active_enzyme_conc")
    total = _num(record, "total_protein_mg_ml")
    method = _text(record, "denominator_method")
    if kind == "total_protein":
        return _fail("value.denominator", "酶浓度来自总蛋白（Bradford / BCA / A280），得到的是表观 kcat",
                     "denominator_missing",
                     "用活性位点滴定等方法测活性酶摩尔浓度，并以此作为 kcat 的分母")
    if kind != "active":
        return _fail("value.denominator", "没有说明 kcat 的分母如何得到，或方法不能确认为活性酶法"
                     + (f"（当前填的是「{method}」）" if method else ""),
                     "denominator_missing",
                     "填写活性酶浓度及其方法；kcat = Vmax / [E]活性，不能用总蛋白代替")
    if active is None:
        return _warn("value.denominator", "分母为活性酶法，但未填活性酶浓度的数值",
                     "补填活性酶浓度及单位", "denominator_missing", protocol=True,
                     total_protein_mg_ml=total)
    unit = _text(record, "active_enzyme_unit") or "nM"
    return _pass("value.denominator", f"活性酶浓度 {active:g} {unit}；分母为活性酶法",
                 active_enzyme_conc=active, total_protein_mg_ml=total)


def _check_purity(record: dict[str, Any]) -> Check:
    purity = _num(record, "purity_percent")
    if purity is None:
        return _warn("batch.purity", "未填报纯度", "补充 SDS-PAGE 纯度（%）", protocol=True)
    if purity < WORKING["min_purity_percent"]:
        return _fail("batch.purity", f"纯度 {purity:g}% 低于 {WORKING['min_purity_percent']:g}%",
                     "value_invalid", "重新纯化，或说明杂蛋白对活性的影响", working=False,
                     purity_percent=purity)
    return _pass("batch.purity", f"纯度 {purity:g}%", purity_percent=purity)


def _check_chain(record: dict[str, Any]) -> Check:
    status = _lower(record, "chain_confirmation_status")
    method = _text(record, "chain_confirmation_method")
    if status in _UNRESOLVED:
        return _fail("chain.confirmed", "测定链未能确证（加工边界或组成不明确）", "chain_unconfirmed",
                     "先用完整质谱和两端定位确证上机链，再提交该记录")
    if status in _CONFIRMED and method:
        return _pass("chain.confirmed", f"测定链已由{method}确证")
    if status in _CONFIRMED:
        return _warn("chain.confirmed", "链已确证但未写方法", "补充链确证方法", "chain_unconfirmed",
                     protocol=True)
    return _warn("chain.confirmed", "未填报测定链的确证情况", "补充链确证方法和状态",
                 "chain_unconfirmed", protocol=True)


def _check_saturation(record: dict[str, Any], bundle: dict[str, Any]) -> Check:
    fit = bundle.get("fit") or {}
    ratio = fit.get("s_max_over_km")
    if ratio is None:
        return _fail("saturation.range", "没有 Km 与最高底物浓度，无法判断是否达到饱和",
                     "saturation_missing", "补填拟合 Km 和本次使用的最高底物浓度")
    if ratio < WORKING["min_s_max_over_km"]:
        return _fail("saturation.range", f"最高底物浓度只有 Km 的 {ratio:.1f} 倍，"
                     f"低于 {WORKING['min_s_max_over_km']:g} 倍", "saturation_missing",
                     "提高最高底物浓度后重测，或改用可溶的底物浓度范围",
                     s_max_over_km=ratio, km=fit.get("km"))
    return _pass("saturation.range", f"最高浓度为 Km 的 {ratio:.1f} 倍（≥ 5）",
                 s_max_over_km=ratio, km=fit.get("km"))


def _check_points(record: dict[str, Any], bundle: dict[str, Any]) -> Check:
    count = _num_or_computed(record, bundle, "n_nonzero_points")
    if count is None:
        return _not_run("fit.points", "未填报非零底物浓度的点数", "补填梯度点数")
    if count < WORKING["min_nonzero_points"]:
        return _warn("fit.points", f"只有 {count:g} 个非零浓度点，少于 {WORKING['min_nonzero_points']}",
                     "把梯度补到 8 个以上非零浓度", protocol=True, n=int(count))
    return _pass("fit.points", f"{count:g} 个非零浓度点", n=int(count))


def _check_consumption(record: dict[str, Any], bundle: dict[str, Any]) -> Check:
    value = _num_or_computed(record, bundle, "consumption_percent")
    if value is None:
        return _not_run("initial_rate.consumption", "无法判断初速窗内的底物消耗",
                        "补填消耗百分比，或上传原始时间序列由系统计算", working=False)
    if value > WORKING["max_consumption_percent"]:
        return _fail("initial_rate.consumption", f"初速窗内底物消耗 {value:.1f}%，"
                     f"超过 {WORKING['max_consumption_percent']:g}%", "consumption_exceeded",
                     "缩短读数窗口或降低酶量后重测")
    return _pass("initial_rate.consumption", f"初速窗内底物消耗 {value:.1f}%", percent=value)


def _check_timepoints(record: dict[str, Any], bundle: dict[str, Any]) -> Check:
    count = _num_or_computed(record, bundle, "timepoints_in_window")
    if count is None:
        return _not_run("initial_rate.multipoint", "不知道初速窗内有几个时间点",
                        "补填线性窗内的时间点数", working=False)
    if count < WORKING["min_timepoints"]:
        return _fail("initial_rate.multipoint", f"初速窗只有 {count:g} 个时间点，"
                     f"少于 {WORKING['min_timepoints']}", "value_invalid",
                     "增加读数点，使线性窗内至少有 4 个时间点")
    return _pass("initial_rate.multipoint", f"线性窗内 {count:g} 个时间点", n=int(count))


def _check_technical_cv(record: dict[str, Any], bundle: dict[str, Any]) -> Check:
    value = _num_or_computed(record, bundle, "technical_cv_percent")
    if value is None:
        return _not_run("replicates.technical_cv", "没有技术重复的 CV", "每点至少双孔并补填 CV",
                        working=False)
    if value > WORKING["max_technical_cv_percent"]:
        return _warn("replicates.technical_cv", f"技术重复 CV {value:.1f}%，"
                     f"超过 {WORKING['max_technical_cv_percent']:g}%", "检查移液与读数后复测",
                     "replicate_cv", protocol=True, percent=value)
    return _pass("replicates.technical_cv", f"技术重复 CV {value:.1f}%", percent=value)


def _check_batches(record: dict[str, Any], context: dict[str, Any], program: Program) -> list[Check]:
    batches = int(context.get("batches_in_condition") or 1)
    checks: list[Check] = []
    if batches < program.min_batches:
        checks.append(_warn("batches.count", f"该条件目前 {batches} 个独立蛋白批次，"
                         f"协议要求 {program.min_batches} 个", "再准备独立表达纯化批次",
                         protocol=True, batches=batches))
    else:
        checks.append(_pass("batches.count", f"{batches} 个独立蛋白批次", batches=batches))
    cv = context.get("batch_cv_percent")
    if cv is None:
        checks.append(_not_run("batches.cv", "批次不足两个，无法计算批间 kcat CV",
                               "补足批次后再评估", working=False))
    elif cv > WORKING["max_batch_cv_percent"]:
        checks.append(_warn("batches.cv", f"批间 kcat CV {cv:.1f}%，"
                         f"超过 {WORKING['max_batch_cv_percent']:g}%", "排查批次间差异",
                         "batch_cv", protocol=True, percent=cv))
    else:
        checks.append(_pass("batches.cv", f"批间 kcat CV {cv:.1f}%", percent=cv))
    return checks


def _check_campaign(record: dict[str, Any], context: dict[str, Any], smiles: str | None) -> Check | None:
    reference = context.get("campaign_reference")
    if reference is None:
        return None
    mine = campaign_conditions(record, smiles)
    if tuple(reference) != mine:
        names = ("底物", "pH", "温度", "读出", "缓冲液", "反应")
        differ = [label for label, left, right in zip(names, reference, mine) if left != right]
        return _fail("campaign.consistent", "同一 campaign 内" + "、".join(differ) + "不一致",
                     "campaign_mixed", "同一 campaign 只放同一底物、同一条件的测定；"
                     "条件不同请另建 campaign", working=False)
    return _pass("campaign.consistent", "与 campaign 内其他记录的条件一致")


#: Provenance fields each protocol names for every row. The temporal pool
#: lists twelve, including the first-measurement article; the specialist draft
#: only asks for row-level provenance.
_PROVENANCE_FIELDS = {
    True: (
        ("measurement_article_doi", "测量文章 DOI"), ("dataset_url", "数据集或稳定记录链接"),
        ("source_file", "原始文件"), ("source_locator", "文件内定位"), ("organism", "来源物种"),
        ("substrate_name", "底物名称"), ("temperature_c", "测定温度"), ("ph", "测定 pH"),
    ),
    False: (
        ("source_file", "原始文件"), ("source_locator", "文件内定位"), ("organism", "来源物种"),
        ("substrate_name", "底物名称"), ("temperature_c", "测定温度"), ("ph", "测定 pH"),
    ),
}


def _check_provenance(record: dict[str, Any], bundle: dict[str, Any],
                      program: Program) -> Check:
    required = _PROVENANCE_FIELDS[program.require_outlet]
    missing = []
    for name, label in required:
        value = record.get(name)
        if value is None or (isinstance(value, str) and not value.strip()):
            missing.append(label)
    if not (_text(record, "gene") or _text(record, "construct_id") or _text(record, "uniprot")):
        missing.append("酶身份")
    if bundle.get("kcat") is None:
        missing.append("数值与单位")
    if missing:
        return _warn("provenance.fields", "来源字段缺：" + "、".join(missing),
                     "按协议补齐逐行来源字段", protocol=True, missing=missing)
    return _pass("provenance.fields", "协议要求的逐行来源字段齐全")


def _check_outlet(record: dict[str, Any], program: Program) -> Check | None:
    if not program.require_outlet:
        return None
    doi = _text(record, "measurement_article_doi")
    url = _text(record, "dataset_url")
    if not doi and not url:
        return _fail("outlet.published", "没有首次测量的文章 DOI 或带稳定 DOI 的预印本",
                     "outlet_missing", "自测数据计入时间池前，先确定发表载体（文章或预印本）",
                     working=False)
    year = _parse_year(record.get("publication_date"))
    cutoff = int(program.temporal_cutoff[:4]) if program.temporal_cutoff else None
    if year is None or (cutoff is not None and year < cutoff):
        return _fail("outlet.temporal", f"首次测量文章的发表时间不满足 {program.temporal_cutoff} 起的要求",
                     "outlet_missing", "核对首次测量文章的发表日期", working=False,
                     publication_date=_text(record, "publication_date"))
    return _pass("outlet.published", f"首次测量发表于 {year} 年（≥ {program.temporal_cutoff}）")


def _check_license(record: dict[str, Any], program: Program) -> Check | None:
    if not program.require_outlet:
        return None
    license_text = re.sub(r"[\s_]+", " ", _lower(record, "license")).strip()
    if license_text in program.accept_licenses:
        return _pass("license.measurement_table", f"测量表许可 {license_text}")
    if not license_text:
        return _fail("license.measurement_table", "没有填写测量表的数据许可", "license",
                     "确认测量表以 CC0 或 CC BY 4.0 发布，并填写许可", working=False)
    return _fail("license.measurement_table", f"许可「{license_text}」不在可接受范围"
                 "（需要 CC0 或 CC BY 4.0）", "license", "更换发表载体或取得再分发授权",
                 working=False, license=license_text)


def _check_homology(record: dict[str, Any], context: dict[str, Any], program: Program) -> Check:
    result = context.get("homology")
    if not result or result.get("status") == "not_run":
        return _not_run("leakage.mmseqs", "尚未对开发集做同源检索（MMseqs2 0.3 / 0.8）",
                        "运行同源预筛", "homology_hit", protocol=program.homology_hit_blocks_protocol,
                        working=False)
    if result["status"] == "hit":
        message = "测定链与开发集序列同源（命中 {} 条）".format(len(result.get("hits") or []))
        if program.homology_hit_blocks_protocol:
            return _fail("leakage.mmseqs", message + "：时间池要求零同源", "homology_hit",
                         "该序列不能进入时间池；可改投学习流", working=False)
        return _warn("leakage.mmseqs", message + "：10-HDA 线允许，残差会偏乐观", None,
                     hits=len(result.get("hits") or []))
    return _pass("leakage.mmseqs", "与开发集无同源命中", hits=0)


def _check_attempt(record: dict[str, Any]) -> list[Check]:
    """Negative and failed attempts are kept; they only need their reason.

    中文：阴性与失败尝试一律保留，只要求写明原因。
    """
    checks: list[Check] = []
    status = _lower(record, "status")
    if not _text(record, "reason"):
        checks.append(_warn("attempt.reason", "未写失败或未检出的原因", "补充原因和观察到的现象"))
    else:
        checks.append(_pass("attempt.reason", "已记录原因"))
    if status in _CENSORED_STATUSES and _num(record, "detection_limit") is None:
        checks.append(_warn("attempt.detection_limit", "删失 / 未检出记录缺少检测限",
                            "填写检测限及单位"))
    return checks


# --- evaluation --------------------------------------------------------------


def evaluate(
    record: dict[str, Any],
    bundle: dict[str, Any],
    context: dict[str, Any] | None = None,
    *,
    program: Program | None = None,
) -> dict[str, Any]:
    """Evaluate every applicable gate for one record bundle.

    ``context`` carries what only the store knows: whether the measurement id
    is a duplicate (``duplicate``), how many independent batches the condition
    now has (``batches_in_condition``), their kcat CV (``batch_cv_percent``),
    the conditions of the campaign (``campaign_reference``), and the result of
    the homology pre-screen (``homology``).

    中文：评估一条记录 bundle 的所有适用门槛。context 提供只有数据库知道的信息：
    测量编号是否重复、该条件的独立批次数与批间 CV、campaign 的基准条件、同源预筛结果。
    """
    context = dict(context or {})
    program = program or PROGRAMS.get(_lower(record, "program"))
    if program is None:
        raise ValueError(f"unknown program {_lower(record, 'program')!r}; "
                         f"expected one of {sorted(PROGRAMS)}")
    status = _lower(record, "status")
    checks: list[Check] = []
    if status == "unspecified":
        # No kcat and no status: say what the row is missing instead of running
        # every gate against an empty value.
        for error in bundle.get("errors") or []:
            checks.append(_fail("intake.errors", error, "intake_error", "按提示修正后重新上传"))
        if not checks:
            checks.append(_fail("status.known", "缺少行状态和 kcat", "value_invalid",
                                "填写 kcat，或把行状态标为 inactive / not_detected / censored 等"))
        return _summarize(record, bundle, checks, program, status="rejected")
    if status != "active":
        if status not in _NEGATIVE_STATUSES:
            checks.append(_fail("status.known", f"行状态「{status}」无法识别", "value_invalid",
                                "行状态请用 active 或 inactive / not_detected / censored / "
                                "failed_expression / failed_purification"))
        else:
            for error in bundle.get("errors") or []:
                checks.append(_warn("intake.errors", error, "修正该字段"))
            checks += _check_attempt(record)
        return _summarize(record, bundle, checks, program,
                          status="attempt" if status in _NEGATIVE_STATUSES else "rejected")

    smiles = None
    for error in bundle.get("errors") or []:
        checks.append(_fail("intake.errors", error, "intake_error", "按提示修正后重新上传"))
    checks.append(_check_identity(record, context))
    checks.append(_check_sequence(record))
    substrate, smiles = _check_substrate(record)
    checks.append(substrate)
    checks += _check_conditions(record, program)
    checks.append(_check_denominator(record))
    checks.append(_check_purity(record))
    checks.append(_check_chain(record))
    if bundle.get("kcat") is None and not bundle.get("errors"):
        checks.append(_fail("value.kcat", "没有得到 kcat", "value_invalid",
                            "补全 Vmax 或活性酶浓度"))
    elif bundle.get("kcat") is not None and bundle["kcat"] <= 0:
        checks.append(_fail("value.kcat", "kcat 不是正数", "value_invalid",
                            "核对单位和活性酶浓度"))
    if bundle.get("fit"):
        checks.append(_check_saturation(record, bundle))
        checks.append(_check_points(record, bundle))
    else:
        checks.append(_fail("saturation.range", "没有拟合信息", "saturation_missing",
                            "补填 Km 和最高底物浓度"))
    checks.append(_check_consumption(record, bundle))
    checks.append(_check_timepoints(record, bundle))
    checks.append(_check_technical_cv(record, bundle))
    checks += _check_batches(record, context, program)
    campaign = _check_campaign(record, context, smiles)
    if campaign is not None:
        checks.append(campaign)
    checks.append(_check_provenance(record, bundle, program))
    for check in (_check_outlet(record, program), _check_license(record, program)):
        if check is not None:
            checks.append(check)
    checks.append(_check_homology(record, context, program))
    return _summarize(record, bundle, checks, program)


def _summarize(record: dict[str, Any], bundle: dict[str, Any], checks: list[Check],
               program: Program, *, status: str | None = None) -> dict[str, Any]:
    is_active = status is None
    working_ready = is_active and not any(check.gates.get("working") for check in checks)
    protocol_ready = working_ready and not any(check.gates.get("protocol") for check in checks)
    reasons = sorted({check.reason_code for check in checks
                      if check.reason_code and (check.gates.get("working")
                                                or check.gates.get("protocol"))})
    if status is None:
        status = "accepted" if working_ready else "rejected"
    return {
        "program": program.as_dict(),
        "status": status,
        "working_ready": working_ready,
        "protocol_ready": protocol_ready,
        "reason_codes": reasons,
        "checks": [check.as_dict() for check in checks],
        "counts": {
            "pass": sum(check.level == "pass" for check in checks),
            "warn": sum(check.level == "warn" for check in checks),
            "fail": sum(check.level == "fail" for check in checks),
            "not_run": sum(check.level == "not_run" for check in checks),
        },
        "label_log10_kcat": bundle.get("log10_kcat") if working_ready else None,
        "next_steps": [check.remedy for check in checks
                       if check.remedy and (check.gates.get("working") or check.level == "warn")],
        "claim_boundary": (
            "检查结果只说明这条记录能否进入工作模型或满足协议门槛；不是对测量值的科学认证。"
        ),
    }
