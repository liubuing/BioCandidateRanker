"""Parse uploaded measurement files into one normalized record shape.

One layout serves all three upload granularities. A ``records`` table carries
the metadata of every measurement (one row each). ``fitted`` uploads stop
there; ``rates`` uploads add a long table of initial rates; ``raw`` uploads add
a plate map and a time-series table. Shared values (assay conditions, campaign)
belong in a two-column ``defaults`` table and are applied to every record row.
The same tables can arrive as CSV/TSV text, as sheets of an XLSX workbook, or
as one JSON object, so the page's manual form and a spreadsheet both end up
here.

Header cells are matched to canonical field names by exact alias first and by
whole-token prefix second, so ``Km (uM)``, ``kcat 误差``, and
``active_enzyme_conc`` all resolve without a fixed column order.

中文：把上传的测量文件解析成统一的记录形状。三种上传粒度共用一种版式：
records 表承载每条测量的元数据；已拟合值到此为止，初速表模式追加一张长表，
原始时间序列模式再追加板图和时间序列表。共用条件放在两列的 defaults 表里，
应用到每一行。同一组表可以来自 CSV/TSV、XLSX 工作表或一个 JSON 对象。
"""

from __future__ import annotations

import base64
import csv
import hashlib
import io
import json
import math
import re
from dataclasses import dataclass, field
from datetime import date, datetime
from typing import Any, Sequence

from . import kinetics

LEVELS = ("fitted", "rates", "raw")

#: Canonical record field -> aliases. Aliases are normalized the same way as
#: header cells, so they are written without spaces or punctuation.
FIELD_ALIASES: dict[str, tuple[str, ...]] = {
    # identity
    "measurement_id": ("measurement_id", "测量编号", "条件编号", "记录编号"),
    "campaign_id": ("campaign_id", "campaign", "活动编号"),
    "program": ("program", "项目线"),
    "lane": ("lane", "数据流"),
    "operator": ("operator", "实验员"),
    "measured_on": ("measured_on", "date", "测定日期"),
    "notes": ("notes", "note", "备注"),
    "status": ("status", "行状态"),
    "reason": ("reason", "失败或待补原因"),
    "detection_limit": ("detection_limit", "检测限"),
    # enzyme and construct
    "construct_id": ("construct_id", "构建体编号"),
    "gene": ("gene",),
    "uniprot": ("uniprot",),
    "organism": ("organism", "来源物种", "种属"),
    "ec": ("ec", "ec_number"),
    "enzyme_type": ("enzyme_type",),
    "sequence": ("sequence", "序列", "实际链", "fasta", "protein_sequence"),
    "mutations": ("mutations", "突变"),
    "tag": ("tag", "标签"),
    "linker": ("linker",),
    "cleavage_site": ("cleavage_site", "酶切位点"),
    "mature_termini": ("mature_termini", "成熟链边界"),
    "plasmid": ("plasmid", "质粒"),
    "expression_host": ("expression_host", "表达宿主"),
    # protein batch
    "batch_id": ("batch_id", "蛋白批次", "批次"),
    "purity_percent": ("purity_percent", "纯度", "purity"),
    "total_protein_mg_ml": ("total_protein_mg_ml", "总蛋白浓度", "total_protein"),
    "active_enzyme_conc": ("active_enzyme_conc", "e_active", "活性酶浓度", "enzyme_conc"),
    "active_enzyme_unit": ("active_enzyme_unit", "e_active_unit", "活性酶单位"),
    "active_fraction": ("active_fraction", "活性比例"),
    "denominator_method": ("denominator_method", "浓度测法", "denominator"),
    "chain_confirmation_method": ("chain_confirmation_method", "链确证方法"),
    "chain_confirmation_status": ("chain_confirmation_status", "链确证状态"),
    "chain_evidence": ("chain_evidence", "链确证证据"),
    # substrate
    "substrate_name": ("substrate_name", "底物"),
    "substrate_smiles": ("substrate_smiles", "底物smiles", "smiles"),
    "substrate_cid": ("substrate_cid", "pubchem_cid", "cid"),
    # assay
    "ph": ("ph", "ph_value"),
    "temperature_c": ("temperature_c", "温度", "temperature"),
    "buffer": ("buffer", "缓冲液"),
    "additives": ("additives", "固定组分", "添加物"),
    "cofactor": ("cofactor", "辅因子"),
    "cofactor_conc": ("cofactor_conc", "辅因子浓度"),
    "readout": ("readout", "读出", "detection"),
    "instrument": ("instrument", "仪器"),
    "reaction": ("reaction", "反应"),
    # values and fit
    "input_level": ("input_level", "数据粒度"),
    "fit_model": ("fit_model", "拟合模型"),
    "kcat_per_km": ("kcat_per_km", "kcatkm", "效率"),
    "kcat_error_type": ("kcat_error_type", "误差类型"),
    "kcat_error": ("kcat_error", "kcat误差"),
    "kcat_unit": ("kcat_unit", "kcat单位"),
    "kcat": ("kcat",),
    "km_error": ("km_error", "km误差"),
    "km_unit": ("km_unit", "km单位"),
    "km": ("km",),
    "vmax_unit": ("vmax_unit", "vmax单位"),
    "vmax": ("vmax",),
    "s_max": ("s_max", "smax", "最高底物浓度", "maximum_substrate"),
    "n_nonzero_points": ("n_nonzero_points", "非零浓度点数"),
    "zero_control": ("zero_control", "零底物对照"),
    "consumption_percent": ("consumption_percent", "底物消耗"),
    "timepoints_in_window": ("timepoints_in_window", "线性窗时间点数"),
    "technical_cv_percent": ("technical_cv_percent", "技术重复cv"),
    "batch_cv_percent": ("batch_cv_percent", "批间cv"),
    # plate-level parameters, usually in the defaults table
    "time_unit": ("time_unit", "时间单位"),
    "conc_unit": ("conc_unit", "浓度单位"),
    "conversion_kind": ("conversion_kind", "信号换算"),
    "epsilon_M_cm": ("epsilon_m_cm", "epsilon", "消光系数"),
    "path_cm": ("path_cm", "光程"),
    # provenance
    "source_file": ("source_file", "原始文件"),
    "source_locator": ("source_locator", "文件内定位"),
    "measurement_article_doi": ("measurement_article_doi", "doi"),
    "publication_date": ("publication_date", "发表日期"),
    "dataset_url": ("dataset_url", "数据链接"),
    "license": ("license", "许可"),
    "family_id": ("family_id",),
    "split": ("split",),
    # rates table
    "substrate_conc": ("substrate_conc", "底物浓度"),
    "rate_unit": ("rate_unit", "速率单位"),
    "rate": ("rate", "初速"),
    "replicate": ("replicate", "重复"),
    # plate map
    "well": ("well", "孔位"),
    "role": ("role", "类型"),
    # time series and standard curve
    "time": ("time", "时间"),
    "concentration": ("concentration", "标准浓度"),
    "signal": ("signal", "信号"),
}
RECORD_FIELDS = tuple(FIELD_ALIASES)
#: Fields that describe one measurement and are therefore never inherited
#: from the shared defaults table.
_PER_RECORD = frozenset({
    "measurement_id", "sequence", "kcat", "kcat_error", "km", "km_error", "vmax", "s_max",
    "active_enzyme_conc", "batch_id", "construct_id", "substrate_smiles", "substrate_name",
    "status", "reason", "detection_limit", "n_nonzero_points", "consumption_percent",
    "technical_cv_percent", "batch_cv_percent", "fit_model", "zero_control",
    "timepoints_in_window", "source_locator", "notes", "measured_on", "purity_percent",
    "total_protein_mg_ml", "active_fraction", "denominator_method",
    "chain_confirmation_method", "chain_confirmation_status", "chain_evidence",
    "kcat_per_km", "input_level",
})
_NUMERIC_FIELDS = frozenset({
    "ph", "temperature_c", "cofactor_conc", "kcat_per_km", "kcat", "kcat_error", "km",
    "km_error", "vmax", "s_max", "n_nonzero_points", "consumption_percent",
    "timepoints_in_window", "technical_cv_percent", "batch_cv_percent", "purity_percent",
    "total_protein_mg_ml", "active_enzyme_conc", "active_fraction", "detection_limit",
    "epsilon_M_cm", "path_cm", "substrate_conc", "rate", "replicate", "time",
    "concentration", "signal", "substrate_cid",
})
#: The fields whose cells are numbers; the templates write them as numbers.
NUMERIC_FIELDS = _NUMERIC_FIELDS
_WINDOW_FIELDS = ("min_points", "max_consumption", "r2_min", "signal_noise", "max_start",
                  "local_tolerance", "local_points")
_TOKEN = re.compile(r"[a-z0-9]+|[\u4e00-\u9fff]+")
_COMPACT = re.compile(r"[^a-z0-9\u4e00-\u9fff]+")
_CJK = re.compile(r"[\u4e00-\u9fff]")
_EXACT: dict[str, str] = {
    alias: name for name, aliases in FIELD_ALIASES.items() for alias in aliases
}
_UNPARSED_WORDS = {"", "-", "--", "na", "n/a", "nd", "n.d.", "n.a.", "none", "null", "待测",
                   "未检出", "无", "/"}
ACTIVE_STATUSES = frozenset({"active", "初试通过", "初审通过", "measured", "ok", "通过"})
_SHEET_ROLES = (
    ("skip", ("说明", "readme", "instruction")),
    ("records", ("记录", "record")),
    ("rates", ("初速", "rate")),
    ("plate_map", ("板图", "plate")),
    ("time_series", ("时间序列", "time")),
    ("standard_curve", ("标准曲线", "standard")),
    ("defaults", ("条件", "default", "meta")),
)


class IngestError(ValueError):
    """An upload that cannot be interpreted at all (as opposed to one bad row).

    中文：整份上传无法解读（区别于个别行有问题）。
    """


@dataclass
class Table:
    """One parsed table: canonical fields and raw headers side by side.

    ``headerless`` marks a two-column ``field, value`` table whose first
    column already holds field names, so there is no header row to skip.

    中文：一张解析后的表：规范字段与原始表头并存。headerless=True 表示这是
    「字段, 值」两列表，第一列本身就是字段名，没有需要跳过的表头行。
    """

    title: str
    fields: list[str | None]
    headers: list[str]
    rows: list[list[Any]]
    headerless: bool = False
    #: field -> unit text taken from the header, e.g. ``Km (mM)`` -> ``{"km": "mM"}``
    units: dict[str, str] = field(default_factory=dict)


#: field -> the field that holds its unit. A unit written in the header, such
#: as ``active_enzyme_conc (nM)``, is copied into that field for every row.
_UNIT_FOR_FIELD = {
    "kcat": "kcat_unit", "km": "km_unit", "vmax": "vmax_unit",
    "active_enzyme_conc": "active_enzyme_unit", "s_max": "conc_unit",
    "substrate_conc": "conc_unit", "rate": "rate_unit",
}
_PARENTHESIS = re.compile(r"[（(]([^（）()]*)[）)]")
#: What a label row above a ``field, value`` table calls its second column.
_VALUE_LABELS = {"value", "val", "v", "值", "数值", "单位", "unit", "内容"}


@dataclass
class Upload:
    """The tables carried by one upload, before any record is built.

    中文：一次上传携带的全部表格，尚未组装成记录。
    """

    defaults: dict[str, Any] = field(default_factory=dict)
    records: list[dict[str, Any]] = field(default_factory=list)
    rates: list[dict[str, Any]] = field(default_factory=list)
    plate_map: list[dict[str, Any]] = field(default_factory=list)
    time_series: dict[str, Any] | None = None
    standard_curve: list[dict[str, Any]] = field(default_factory=list)
    files: list[dict[str, Any]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


# --- header matching ---------------------------------------------------------


def _normalize(text: Any) -> str:
    raw = str(text or "").strip().lower()
    for old, new in (("µ", "u"), ("μ", "u"), ("⁻¹", "1"), ("⁻", "-"), ("°", "")):
        raw = raw.replace(old, new)
    return raw


def field_for(cell: Any) -> str | None:
    """Return the canonical field a header cell names, or ``None``.

    中文：返回表头单元格对应的规范字段名，无法识别时返回 None。
    """
    text = _normalize(cell)
    if not text:
        return None
    compact = _COMPACT.sub("", text)
    if compact in _EXACT:
        return _EXACT[compact]
    tokens = _TOKEN.findall(text)
    for size in range(len(tokens), 0, -1):
        name = _EXACT.get("_".join(tokens[:size]))
        if name is not None:
            return name
    return None


def _sheet_role(name: str) -> str | None:
    """Map a sheet or file name to a table role when the name itself says it.

    中文：当工作表或文件名已经说明用途时，直接据此判定表格角色。
    """
    text = _normalize(name)
    for role, hints in _SHEET_ROLES:
        if any(hint in text for hint in hints):
            return role
    return None


def _classify(fields: Sequence[str | None]) -> str | None:
    known = {name for name in fields if name}
    if fields and fields[0] == "time":
        return "time_series"
    if "well" in known:
        return "plate_map"
    if "substrate_conc" in known and "rate" in known:
        return "rates"
    if "concentration" in known and "signal" in known:
        return "standard_curve"
    if known & {"measurement_id", "sequence", "kcat", "construct_id", "substrate_smiles",
                "batch_id"}:
        return "records"
    return None


# --- file decoding -----------------------------------------------------------


def _file_bytes(item: dict[str, Any]) -> bytes:
    if item.get("b64") is not None:
        try:
            return base64.b64decode(str(item["b64"]), validate=False)
        except (ValueError, TypeError) as error:
            raise IngestError(f"{item.get('name', 'file')}: body is not valid base64") from error
    return str(item.get("text", "")).encode("utf-8")


def _decode_text(payload: bytes) -> str:
    for encoding in ("utf-8-sig", "gb18030"):
        try:
            return payload.decode(encoding)
        except UnicodeDecodeError:
            continue
    return payload.decode("utf-8", errors="replace")


def _cell(value: Any) -> Any:
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return value
    if isinstance(value, datetime):
        return value.date().isoformat()
    if isinstance(value, date):
        return value.isoformat()
    text = str(value).strip()
    return text or None


def _width(row: Sequence[Any]) -> int:
    return max((position for position, cell in enumerate(row) if cell is not None),
               default=-1) + 1


def _xlsx_tables(payload: bytes, name: str) -> list[tuple[str, list[list[Any]]]]:
    try:
        import openpyxl  # optional dependency: absent on a minimal install
    except ImportError as error:
        raise IngestError("读取 xlsx 需要 openpyxl；请改用 CSV，或安装 openpyxl") from error
    try:
        workbook = openpyxl.load_workbook(io.BytesIO(payload), read_only=True, data_only=True)
    except Exception as error:  # noqa: BLE001 - any unreadable workbook is one failure
        raise IngestError(f"{name}: cannot read workbook ({type(error).__name__})") from error
    tables = []
    for sheet in workbook.worksheets:
        rows = [[_cell(value) for value in row] for row in sheet.iter_rows(values_only=True)]
        tables.append((sheet.title, rows))
    workbook.close()
    return tables


def _text_table(payload: bytes, name: str) -> list[tuple[str, list[list[Any]]]]:
    text = _decode_text(payload)
    if not any(line.strip() for line in text.splitlines()):
        raise IngestError(f"{name}: file is empty")
    first = next(line for line in text.splitlines() if line.strip())
    delimiter = max((",", ";", "\t"), key=first.count)
    if first.count(delimiter) == 0:
        delimiter = "\t"
    rows = [[_cell(value) for value in row]
            for row in csv.reader(io.StringIO(text), delimiter=delimiter)]
    return [(name, rows)]


def _tables(item: dict[str, Any]) -> list[tuple[str, list[list[Any]]]]:
    name = str(item.get("name", "upload"))
    payload = _file_bytes(item)
    suffix = name.lower().rsplit(".", 1)[-1] if "." in name else ""
    if suffix in ("xlsx", "xlsm"):
        return _xlsx_tables(payload, name)
    if suffix in ("csv", "tsv", "txt", ""):
        return _text_table(payload, name)
    raise IngestError(f"{name}: unsupported file type .{suffix}; use xlsx, csv, tsv, txt, or json")


# --- table parsing -----------------------------------------------------------


def _number(value: Any) -> tuple[float | None, bool]:
    """Parse a number from a cell; the flag reports text that looked numeric.

    ``12.5 ± 0.3`` yields 12.5; ``<0.01`` or ``n.d.`` yield no number. The flag
    is true when non-empty text was present but no number could be taken, so
    the caller can ask for a censored value explicitly.

    中文：从单元格解析数字。返回数值和「有文本但取不出数字」的标记。
    """
    if value is None:
        return None, False
    if isinstance(value, bool):
        return float(value), False
    if isinstance(value, (int, float)):
        return float(value), False
    text = str(value).strip()
    if _normalize(text) in _UNPARSED_WORDS:
        return None, False
    cleaned = re.sub(r"(?<=\d),(?=\d{3}\b)", "", text)
    match = re.match(r"^[+\-]?\d+(?:\.\d+)?(?:[eE][+\-]?\d+)?", cleaned)
    if match:
        return float(match.group(0)), False
    return None, True


def _boolean(value: Any) -> bool | None:
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    text = _normalize(value)
    if text in ("true", "yes", "y", "1", "是", "有"):
        return True
    if text in ("false", "no", "n", "0", "否", "无"):
        return False
    return None


def _snake(value: Any) -> str | None:
    """Lowercase an enum-like cell and join words with underscores.

    中文：把枚举类单元格转成小写下划线形式。
    """
    text = str(value or "").strip()
    if not text:
        return None
    if _CJK.search(text):
        return text
    return re.sub(r"[\s\-]+", "_", text.lower()).strip("_")


def _sequence(value: Any) -> str | None:
    text = str(value or "")
    if ">" in text:  # a pasted FASTA record: drop the header line
        text = "".join(line for line in text.splitlines() if not line.strip().startswith(">"))
    compact = re.sub(r"\s+", "", text).upper()
    return compact or None


def _as_table(title: str, rows: Sequence[Sequence[Any]], *, headerless: bool = False) -> Table | None:
    """Locate the header row and trim every data row to the header's width.

    With ``headerless`` there is no header: the first column holds field names
    and the second their values (a defaults table).

    中文：定位表头行，并把每个数据行裁到表头宽度。headerless=True 时表无表头：
    第一列是字段名，第二列是值（defaults 表）。
    """
    body = [list(row) for row in rows if any(cell is not None for cell in row)]
    if not body:
        return None
    if headerless:
        # A "field | value" label row above the pairs is a header, not data.
        first = body[0]
        labelled = (len(first) > 1 and _normalize(first[1]) in _VALUE_LABELS)
        unnamable = (field_for(first[0]) is None and _number(first[0])[0] is None
                     and _number(first[-1])[0] is None)
        if len(body) > 1 and (labelled or unnamable):
            body = body[1:]
        return Table(title, [None, None], ["field", "value"], body, headerless=True)
    header_index = None
    for index, row in enumerate(body[:20]):
        width = _width(row)
        if width < 2:
            continue
        candidate = [field_for(cell) for cell in row[:width]]
        if sum(name is not None for name in candidate) >= 2 or candidate[0] == "time":
            header_index = index
            break
    if header_index is None:
        return None
    header = body[header_index]
    width = _width(header)
    fields = [field_for(cell) for cell in header[:width]]
    if any(name is not None and fields.count(name) > 1 for name in fields):
        raise IngestError(f"「{title}」有两列表头映射到同一个字段")
    data = [(row + [None] * width)[:width] for row in body[header_index + 1:]]
    units: dict[str, str] = {}
    for cell, name in zip(header, fields):
        match = _PARENTHESIS.search(str(cell)) if name in _UNIT_FOR_FIELD else None
        if match and match.group(1).strip():
            units[name] = match.group(1).strip()
    return Table(title, fields, [str(cell) for cell in header[:width]], data, units=units)


def _row_dicts(table: Table) -> list[dict[str, Any]]:
    """Project a table onto its canonical fields, dropping empty cells.

    中文：把表投影到规范字段上，去掉空单元格。
    """
    out = []
    for row in table.rows:
        entry = {name: cell for name, cell in zip(table.fields, row)
                 if name is not None and cell is not None}
        for name, unit in table.units.items():
            entry.setdefault(_UNIT_FOR_FIELD[name], unit)
        out.append(entry)
    return out


def _is_defaults(rows: Sequence[Sequence[Any]]) -> bool:
    """Recognize an unlabeled two-column ``field, value`` table.

    中文：识别没有命名标注的两列「字段, 值」表。
    """
    body = [row for row in rows if any(cell is not None for cell in row)]
    if len(body) < 2 or any(_width(row) > 2 for row in body):
        return False
    named = sum(field_for(row[0]) is not None for row in body)
    return named >= 2 and named * 2 >= len(body)


def _time_unit_from_header(header: str, fallback: Any) -> str:
    text = _normalize(header).replace("time", "").replace("时间", "")
    try:
        kinetics.parse_time_unit(text)
        return text
    except ValueError:
        return str(fallback or "s")


def parse_upload(files: Sequence[dict[str, Any]], *, mode: str) -> Upload:
    """Read every uploaded file into an :class:`Upload`.

    ``mode`` only decides which tables are required afterwards; it never
    changes how a table is read.

    中文：把每个上传文件读入 Upload。mode 只决定之后需要哪些表，不改变读表方式。
    """
    if mode not in LEVELS:
        raise IngestError(f"unknown input level {mode!r}; expected one of {LEVELS}")
    upload = Upload()
    for item in files:
        name = str(item.get("name", "upload"))
        payload = _file_bytes(item)
        upload.files.append({
            "name": name,
            "size_bytes": len(payload),
            "sha256": hashlib.sha256(payload).hexdigest(),
        })
        if name.lower().endswith(".json"):
            _merge_json(upload, _json_object(payload, name))
            continue
        for title, rows in _tables(item):
            role = _sheet_role(title) or _sheet_role(name)
            if role == "skip":
                continue
            if role is None and _is_defaults(rows):
                role = "defaults"
            table = _as_table(title, rows, headerless=(role == "defaults"))
            if table is None:
                upload.warnings.append(f"「{title}」没有可识别的表头，已跳过")
                continue
            if role is None:
                role = _classify(table.fields)
            if role is None:
                if table.rows:
                    upload.warnings.append(f"「{title}」的表头无法识别，已跳过")
                continue
            _merge_table(upload, role, table)
    return upload


def _json_object(payload: bytes, name: str) -> dict[str, Any]:
    try:
        document = json.loads(_decode_text(payload))
    except json.JSONDecodeError as error:
        raise IngestError(f"{name}: invalid JSON") from error
    if not isinstance(document, dict):
        raise IngestError("JSON upload must be one object")
    return document


def _merge_json(upload: Upload, document: dict[str, Any]) -> None:
    for role, keys in (("defaults", ("defaults", "条件")), ("records", ("records", "记录")),
                       ("rates", ("rates", "初速")), ("plate_map", ("plate_map", "板图")),
                       ("standard_curve", ("standard_curve", "标准曲线")),
                       ("time_series", ("time_series", "时间序列"))):
        body = next((document[key] for key in keys if key in document), None)
        if body is None:
            continue
        if role == "defaults":
            if not isinstance(body, dict):
                raise IngestError("JSON defaults must be an object")
            for key, value in body.items():
                name = field_for(key)
                if name is None:
                    upload.warnings.append(f"defaults 里的「{key}」不是可识别的字段")
                else:
                    upload.defaults[name] = value
        elif role == "time_series":
            _set_time_series(upload, **_time_series_from_json(body))
        else:
            if not isinstance(body, list) or not all(isinstance(row, dict) for row in body):
                raise IngestError(f"JSON {role} must be a list of objects")
            rows = [{(field_for(key) or f"_unknown:{key}"): value for key, value in row.items()
                     if value is not None and value != ""} for row in body]
            names = sorted({name for row in rows for name in row}, key=_field_order)
            table = Table("json", names, list(names),
                          [[row.get(name) for name in names] for row in rows])
            _merge_table(upload, role, table)


def _field_order(name: str) -> tuple[int, str]:
    order = RECORD_FIELDS.index(name) if name in RECORD_FIELDS else len(RECORD_FIELDS)
    return order, name


def _time_series_from_json(body: Any) -> dict[str, Any]:
    if (not isinstance(body, dict) or not isinstance(body.get("time"), list)
            or not isinstance(body.get("wells"), dict)):
        raise IngestError('JSON time_series must be {"time_unit": ..., "time": [...], '
                          '"wells": {"A1": [...]}}')
    times = [_number(value)[0] for value in body["time"]]
    wells = {kinetics.normalize_well(name): [_number(value)[0] for value in values]
             for name, values in body["wells"].items()}
    return {"time_unit": body.get("time_unit") or "s", "times": times, "wells": wells,
            "source": "json"}


def _merge_table(upload: Upload, role: str, table: Table) -> None:
    if role == "defaults":
        # A wide sheet has a field name in each header cell and one value row;
        # a two-column sheet has field names in the first column of every row.
        if not table.headerless and sum(name is not None for name in table.fields) >= 2:
            if not table.rows:
                return
            for name, cell in zip(table.fields, table.rows[0]):
                if name is not None and cell is not None:
                    upload.defaults[name] = cell
            return
        for row in table.rows:
            name = field_for(row[0])
            if name is None:
                upload.warnings.append(f"defaults 行「{row[0]}」不是可识别的字段，已跳过")
            elif len(row) > 1:
                upload.defaults[name] = row[1]
        return
    if role == "time_series":
        if not table.rows:
            raise IngestError(f"「{table.title}」没有数据行")
        times = [_number(row[0])[0] for row in table.rows]
        if any(value is None for value in times):
            raise IngestError(f"「{table.title}」的时间列有无法解析的值")
        wells = {kinetics.normalize_well(header): [_number(row[index])[0] for row in table.rows]
                 for index, header in enumerate(table.headers) if index > 0 and header}
        _set_time_series(
            upload, times=times, wells=wells,
            time_unit=_time_unit_from_header(table.headers[0], upload.defaults.get("time_unit")),
            source=table.title)
        return
    rows = _row_dicts(table)
    if role == "records":
        upload.records.extend(rows)
    elif role == "rates":
        upload.rates.extend(rows)
    elif role == "plate_map":
        upload.plate_map.extend(rows)
    elif role == "standard_curve":
        upload.standard_curve.extend(rows)
    else:  # pragma: no cover - the classifier never returns anything else
        raise IngestError(f"unexpected table role {role}")


def _set_time_series(upload: Upload, *, times: list[Any], wells: dict[str, list[Any]],
                     time_unit: Any, source: str) -> None:
    if upload.time_series is not None:
        raise IngestError("一次上传只能包含一块板的时间序列；多块板请分多次上传")
    upload.time_series = {"time_unit": time_unit, "times": times, "wells": wells,
                          "source": source}


# --- record bundles ----------------------------------------------------------


_CONVERSION_KINDS = {
    "identity": "identity", "none": "identity", "signal_is_concentration": "identity",
    "浓度": "identity", "无需换算": "identity",
    "extinction": "extinction", "absorbance": "extinction", "beer_lambert": "extinction",
    "吸光度": "extinction", "消光系数": "extinction", "比尔定律": "extinction",
    "standard_curve": "standard_curve", "standard": "standard_curve", "标准曲线": "standard_curve",
}


def _conversion(defaults: dict[str, Any], standard_points: Sequence[tuple[float, float]]) -> dict:
    """Build the signal-to-concentration spec named in the defaults table.

    中文：按 defaults 表的说明构造信号到浓度的换算配置。
    """
    key = _snake(defaults.get("conversion_kind")) or "identity"
    kind = _CONVERSION_KINDS.get(key)
    if kind is None:
        raise IngestError(f"conversion_kind「{defaults.get('conversion_kind')}」无法识别；"
                          "可选 identity / extinction / standard_curve")
    spec: dict[str, Any] = {"kind": kind}
    if kind == "extinction":
        epsilon = _number(defaults.get("epsilon_M_cm", 6220.0))[0]
        path = _number(defaults.get("path_cm", 1.0))[0]
        if epsilon is None or path is None:
            raise IngestError("extinction 换算需要数字形式的 epsilon_M_cm 和 path_cm")
        spec["epsilon_M_cm"] = epsilon
        spec["path_cm"] = path
    return spec


def _normalize_record(raw: dict[str, Any]) -> tuple[dict[str, Any], list[str]]:
    """Coerce every field to its declared type and collect unreadable values.

    中文：把每个字段转成声明的类型，并收集无法读取的值。
    """
    record: dict[str, Any] = {}
    unreadable: list[str] = []
    for name in RECORD_FIELDS:
        if name not in raw:
            continue
        value = raw[name]
        # an empty cell says nothing: it must not become the text "None"
        if value is None or (isinstance(value, str) and not value.strip()):
            continue
        if name in _NUMERIC_FIELDS:
            number, unparsed = _number(value)
            if number is None and unparsed:
                unreadable.append(f"{name} 的值「{value}」无法解析为数字")
            record[name] = number
        elif name == "sequence":
            record[name] = _sequence(value)
        elif name == "zero_control":
            record[name] = _boolean(value)
        elif name in ("status", "program", "lane", "split", "fit_model", "role",
                      "conversion_kind", "enzyme_type"):
            record[name] = _snake(value)
        else:
            # Units are kept verbatim: "min^-1" must not have its hyphen turned into
            # an underscore, and parse_unit does its own normalization.
            record[name] = str(value).strip()
    extra = {key: value for key, value in raw.items() if key not in RECORD_FIELDS}
    if extra:
        record["extra"] = extra
    return record, unreadable


def _status_of(record: dict[str, Any]) -> str:
    status = record.get("status")
    if status is None:
        return "active" if record.get("kcat") is not None or record.get("input_level") in (
            "rates", "raw") else "unspecified"
    if status in ACTIVE_STATUSES:
        return "active"
    return status


def build_bundles(upload: Upload, *, mode: str, window: dict[str, Any] | None = None,
                  forced: dict[str, Sequence[int]] | None = None) -> list[dict[str, Any]]:
    """Combine the parsed tables into one bundle per measurement row.

    Each bundle holds the normalized record, the derived fit and kcat, the
    per-well or per-concentration data the page draws, and the errors and
    warnings that make the row unusable or doubtful. In ``raw`` mode ``forced``
    holds the ``(start, end)`` window a user chose for a well.

    中文：把解析出的表组合成每条测量一个 bundle：规范化记录、推导的拟合与 kcat、
    页面作图用的逐孔或逐浓度数据，以及使该行不可用或存疑的错误与警告。
    raw 模式下 forced 为用户为某孔手选的 (start, end) 窗口。
    """
    if not upload.records:
        raise IngestError("没有记录表：需要一个名为「记录」的表，或含 measurement_id / sequence / "
                          "kcat 等表头的 CSV")
    if mode == "rates" and not upload.rates:
        raise IngestError("初速表模式需要一张「初速」表（列：measurement_id, substrate_conc, rate）")
    if mode == "raw" and (upload.time_series is None or not upload.plate_map):
        raise IngestError("原始时间序列模式需要「时间序列」表和「板图」表")

    shared = {name: value for name, value in upload.defaults.items()
              if name in RECORD_FIELDS and name not in _PER_RECORD}
    leaked = sorted(name for name in upload.defaults if name in _PER_RECORD)
    warnings = list(upload.warnings)
    if leaked:
        warnings.append("defaults 表里的逐条测量字段不会被继承：" + "、".join(leaked))

    plate = None
    if mode == "raw":
        plate = _process_plate(upload, window, forced)
        if plate["blank"] is None:
            warnings.append("板图里没有空白孔（role = blank）：没有做空白扣除")
    known = {str(row.get("measurement_id")) for row in upload.records
             if row.get("measurement_id") is not None}
    source_rows = upload.plate_map if mode == "raw" else upload.rates
    orphans = sorted({str(row["measurement_id"]) for row in source_rows
                      if row.get("measurement_id") is not None
                      and str(row["measurement_id"]) not in known})
    if orphans:
        table_name = "板图" if mode == "raw" else "初速表"
        warnings.append(f"{table_name}里这些测量编号不在记录表中，对应数据已忽略："
                        + "、".join(orphans))

    bundles: list[dict[str, Any]] = []
    for index, row in enumerate(upload.records, start=1):
        merged = dict(shared)
        merged.update(row)
        if merged.get("input_level") is not None and _snake(merged["input_level"]) != mode:
            raise IngestError(f"第 {index} 行的 input_level 是「{merged['input_level']}」，"
                              f"与上传模式 {mode} 不一致")
        merged["input_level"] = mode
        record, unreadable = _normalize_record(merged)
        errors: list[str] = []
        if record.get("measurement_id") is None:
            if mode == "fitted":
                record["measurement_id"] = f"m{index:03d}"
                warnings.append(f"第 {index} 行没有 measurement_id，已自动编号 m{index:03d}")
            else:
                errors.append("缺少 measurement_id，无法与速率数据对应")
        record["measurement_id"] = record.get("measurement_id")
        record["status"] = _status_of(record)
        if record["status"] == "unspecified":
            errors.append("缺少行状态 status（active / inactive / not_detected / censored / "
                          "failed_expression / failed_purification）")
        points: list[dict[str, Any]] = []
        wells: list[dict[str, Any]] = []
        fit: dict[str, Any] | None = None
        kcat: float | None = None
        computed: dict[str, Any] = {}
        row_warnings: list[str] = []
        if record["status"] == "active":
            if mode == "fitted":
                kcat, fit = _fitted_values(record, errors)
                if kcat is None and not errors:
                    errors.append("缺少 kcat 值；若该条件没有活性，请填写行状态和检测限")
            else:
                result = _derive_rates(record, mode, upload, plate, errors)
                points, wells = result["points"], result["wells"]
                fit, kcat, computed = result["fit"], result["kcat"], result["computed"]
                row_warnings += result["notes"]
        if record["status"] not in ("active", "unspecified"):
            row_warnings.append(f"行状态为「{record['status']}」：已保留为尝试记录，不产生标签")
        bundles.append({
            "record": record,
            "fit": fit,
            "kcat": kcat,
            "log10_kcat": None if kcat is None or kcat <= 0 else round(math.log10(kcat), 6),
            "points": points,
            "wells": wells,
            "computed": computed,
            "errors": errors + unreadable,
            "warnings": row_warnings,
        })
    if warnings:
        for bundle in bundles:
            bundle["warnings"] = warnings + bundle["warnings"]
    return bundles


def _fitted_values(record: dict[str, Any], errors: list[str]) -> tuple[float | None, dict | None]:
    kcat_value = record.get("kcat")
    kcat = None
    if kcat_value is not None:
        try:
            unit = kinetics.parse_unit(record.get("kcat_unit") or "s^-1")
            if not unit.is_rate or unit.amount != 1.0:
                raise ValueError("kcat 的单位必须是每单位时间，例如 s^-1 或 min^-1")
            kcat = kcat_value / unit.per_time
        except ValueError as error:
            errors.append(f"kcat 单位：{error}")
    km = record.get("km")
    s_max = record.get("s_max")
    try:
        km_factor = kinetics.parse_unit(record.get("km_unit") or "uM").amount
        s_factor = kinetics.parse_unit(record.get("conc_unit") or record.get("km_unit") or "uM").amount
    except ValueError as error:
        errors.append(f"Km / Smax 单位：{error}")
        return kcat, None
    ratio = None
    if km and s_max and km > 0:
        ratio = (s_max * s_factor) / (km * km_factor)
    return kcat, {"model": record.get("fit_model") or "reported", "km": km, "s_max": s_max,
                  "km_unit": record.get("km_unit") or "uM", "s_max_over_km": ratio,
                  "source": "experimenter_reported"}


def _derive_rates(record: dict[str, Any], mode: str, upload: Upload, plate: dict | None,
                  errors: list[str]) -> dict[str, Any]:
    measurement_id = record.get("measurement_id")
    points: list[dict[str, Any]] = []
    wells: list[dict[str, Any]] = []
    notes: list[str] = []
    if mode == "raw":
        assert plate is not None
        points = [dict(row) for row in plate["summary"] if row["measurement_id"] == measurement_id]
        # the rates live on their own rows; a well without a valid window has none
        rated = {row["well"]: row for row in plate["rates"]}
        wells = [{key: rated.get(well["well"], well).get(key) for key in (
                     "well", "role", "replicate", "substrate_conc", "conc_unit", "window",
                     "chosen_by", "times", "product", "rate_uM_min")}
                 for well in plate["wells"] if well.get("measurement_id") == measurement_id]
        # A refused well costs its measurement one replicate; say so for the
        # wells of this measurement only, and in the reader's language.
        for well in wells:
            window = well.get("window")
            if (well["role"] != "reaction" or well.get("substrate_conc") is None
                    or window["valid"]):
                continue
            reason = kinetics.WINDOW_REASONS.get(window["reason"], window["reason"])
            if well.get("chosen_by") == "user":
                notes.append(f"孔 {well['well']} 手选的线性窗未通过检查（{reason}），该孔不参与计算；"
                             "可重新选窗，或恢复自动选窗")
            else:
                notes.append(f"孔 {well['well']} 没有合格的线性初速窗（{reason}），该孔不参与计算；"
                             "可在图上手动选窗后重新检查")
    else:
        groups: dict[float, list[float]] = {}
        for row in upload.rates:
            if str(row.get("measurement_id")) != str(measurement_id):
                continue
            try:
                conc = _number(row.get("substrate_conc"))[0]
                rate = _number(row.get("rate"))[0]
                if conc is None or rate is None:
                    raise ValueError("浓度或速率为空")
            except ValueError as error:
                errors.append(f"初速表：{error}")
                continue
            try:
                conc_amount = kinetics.parse_unit(row.get("conc_unit") or "uM").amount
            except ValueError as error:
                errors.append(f"初速表的浓度单位：{error}")
                continue
            try:
                rate_unit = kinetics.parse_unit(row.get("rate_unit") or "uM/min")
                if not rate_unit.is_rate:
                    raise ValueError("不是「浓度/时间」")
            except ValueError as error:
                errors.append(f"初速表的速率单位「{row.get('rate_unit')}」无法使用（{error}）；"
                              "需要 uM/min、nM/s 这类浓度/时间单位，比活性（umol/min/mg）不能用于 kcat")
                continue
            conc_um = conc * conc_amount / 1e-6
            rate_um_min = rate * rate_unit.amount / rate_unit.per_time * 60.0 * 1e6
            groups.setdefault(round(conc_um, 6), []).append(rate_um_min)
        for conc_um in sorted(groups):
            stats = kinetics.replicate_stats(groups[conc_um])
            points.append({"measurement_id": measurement_id, "substrate_conc": conc_um,
                           "rate_uM_min": stats["mean"], "sd": stats["sd"],
                           "cv_percent": stats["cv_percent"], "n": stats["n"]})
    enzyme = record.get("active_enzyme_conc")
    if enzyme is None:
        errors.append("缺少活性酶浓度 active_enzyme_conc：kcat = Vmax / [E]活性，不能用总蛋白代替")
    result = kinetics.fit_from_summary(
        points, measurement_id=measurement_id,
        enzyme_conc=enzyme, enzyme_unit=record.get("active_enzyme_unit") or "nM",
        model=record.get("fit_model") or "auto")
    if result["error"]:
        errors.append(result["error"])
    cvs = [row["cv_percent"] for row in points if row.get("cv_percent") is not None]
    # A hand-picked window that was refused is not used, so its consumption is
    # not held against the record. An automatic window refused for consumption
    # means the assay itself was too fast, and that is held against it.
    consumptions = [well["window"]["consumption"] for well in wells
                    if well.get("window") and well["window"].get("consumption") is not None
                    and (well["window"]["valid"] or well.get("chosen_by") != "user")]
    computed = {
        "n_nonzero_points": len(points),
        "technical_cv_percent": max(cvs) if cvs else None,
        "consumption_percent": (100.0 * max(consumptions)) if consumptions else None,
        "timepoints_in_window": min((well["window"]["n_points"] for well in wells
                                     if well.get("window") and well["window"]["valid"]),
                                    default=None),
    }
    if mode == "raw":
        # what the page needs to caption the curves: how signal became
        # concentration, and which wells were subtracted as blank
        computed["plate"] = {key: plate[key] for key in ("conversion", "blank", "time_unit", "conc_unit")}
    return {"points": points, "wells": wells, "fit": result["fit"], "kcat": result["kcat"],
            "computed": computed, "notes": notes}


def _process_plate(upload: Upload, window: dict[str, Any] | None,
                   forced: dict[str, Sequence[int]] | None = None) -> dict[str, Any]:
    assert upload.time_series is not None
    plate_map: list[dict[str, Any]] = []
    for row in upload.plate_map:
        conc, unparsed = _number(row.get("substrate_conc"))
        if unparsed:
            raise IngestError(f"板图的 substrate_conc「{row.get('substrate_conc')}」无法解析")
        measurement_id = None if row.get("measurement_id") is None else str(row["measurement_id"])
        role = row.get("role") or kinetics.ROLES[0]
        if row.get("role") is None:
            # A well that belongs to no measurement cannot be a reaction well: it
            # is a blank. One that names a measurement but no substrate is the
            # zero-substrate control of that measurement.
            if measurement_id is None:
                role = "blank"
            elif conc is None:
                role = "zero_control"
        plate_map.append({
            "well": row.get("well"),
            "measurement_id": measurement_id,
            "substrate_conc": conc,
            "role": role,
            "replicate": _number(row.get("replicate"))[0],
        })
    # a unit is shown back to the experimenter as written, not as an enum
    conc_unit = str(upload.defaults.get("conc_unit") or "uM").strip() or "uM"
    standards = []
    for row in upload.standard_curve:
        amount, _ = _number(row.get("concentration"))
        signal, _ = _number(row.get("signal"))
        if amount is not None and signal is not None:
            standards.append((amount, signal))
    options = {}
    for key, value in (window or {}).items():
        number = _number(value)[0]
        if key not in _WINDOW_FIELDS or number is None or not math.isfinite(number):
            continue
        # the three that count points must be whole numbers
        options[key] = int(number) if key in ("min_points", "max_start", "local_points") else number
    return kinetics.process_plate(
        upload.time_series["times"], upload.time_series["wells"], plate_map,
        time_unit=upload.defaults.get("time_unit") or upload.time_series["time_unit"],
        conc_unit=conc_unit,
        conversion=_conversion(upload.defaults, standards),
        window=options,
        forced={kinetics.normalize_well(well): span for well, span in (forced or {}).items()},
    )
