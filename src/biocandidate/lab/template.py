"""Downloadable workbook templates for the three upload granularities.

A template is the contract between the experimenter's spreadsheet and the
parser: its headers are the names :mod:`biocandidate.lab.ingest` resolves, its
sheets carry the names the parser recognises, and its units sit in the header
parentheses the parser reads. Building it from the same field table the parser
uses keeps the two from drifting apart.

Each template carries one worked example, and the three examples are the same
measurement seen at three granularities: the rates and raw templates derive
their numbers from one Michaelis-Menten curve, so an untouched template uploads
cleanly, recovers the example's kcat and Km, and shows what a passing record
looks like. A test pins that round trip.

The workbook is generated with openpyxl when it is installed. Without it the
same tables are returned as a zip of CSV files, so a template is always
available.

中文：三种上传粒度的可下载模板。模板的表头就是解析器能识别的字段名，工作表名
就是解析器认识的名字，单位写在表头的括号里。每种模板带一个示例，三个示例是
同一次测量的三种粒度：初速与原始数据模板的数字来自同一条 Michaelis-Menten 曲线，
原样上传即可通过检查并回收示例的 kcat 与 Km。装有 openpyxl 时生成 xlsx，
否则返回同样内容的 CSV 压缩包。
"""

from __future__ import annotations

import csv
import io
import zipfile
from typing import Any, Sequence

from . import ingest

EXAMPLE_SEQUENCE = "MSTAGKVIKCKAAVLWELKKPMSRSELVKLKTHDPLVGVGTKVLDAVATMDESKFVLKELDSNADAVGAVGALVGVGNKVFDEMKKAVAEAGATVMAVATEKSGFVAGVVKASGAAVAAVTEGATTTTTTAEEAKK"  # noqa: E501 - an example row, not a real construct
EXAMPLE_ID = "示例-请删除"

#: The worked example: one alcohol dehydrogenase measurement. Every number in
#: the rates and raw templates follows from these four values.
EXAMPLE_KCAT = 4.2          # s^-1
EXAMPLE_KM = 180.0          # uM
EXAMPLE_ENZYME = 100.0      # nM
EXAMPLE_CONCS = (25, 50, 100, 200, 400, 800, 1200, 2000)   # uM, eight non-zero points
EXAMPLE_TIMES = tuple(range(0, 121, 15))                   # s, nine readings
#: Row B carries the same wells as row A at +1.2 %, a typical pipetting spread.
_REPLICATE_FACTOR = {"A": 0.988, "B": 1.012}

#: (header, required, what to write). ``header`` is what the template prints;
#: the parser resolves it to a canonical field.
RECORD_FIELDS: tuple[tuple[str, bool, str], ...] = (
    ("measurement_id", True, "测量编号：一个构建体 × 一个底物 × 一组条件 × 一个蛋白批次，唯一"),
    ("construct_id", True, "构建体编号"),
    ("gene", False, "基因名"),
    ("uniprot", False, "UniProt 登录号"),
    ("organism", True, "来源物种"),
    ("sequence", True, "实际测活性的那条链的完整序列（含保留的标签），单行"),
    ("mutations", False, "突变，按源文编号"),
    ("batch_id", True, "独立表达纯化批次的编号"),
    ("purity_percent", False, "SDS-PAGE 纯度（%），要求 ≥90"),
    ("active_enzyme_conc (nM)", True, "活性酶摩尔浓度；kcat 的分母"),
    ("denominator_method", True, "活性酶浓度怎么测的，如 active_site_titration；总蛋白法（Bradford/BCA/A280）不接受"),
    ("chain_confirmation_method", False, "测定链的确证方法，如完整质谱 + 两端定位"),
    ("chain_confirmation_status", False, "confirmed / unresolved"),
    ("substrate_name", True, "底物名称"),
    ("substrate_smiles", True, "底物的 SMILES（单一化合物）"),
    ("reaction", False, "反应，如 butanol + NAD+ -> butanal + NADH（10-HDA 线必填）"),
    ("status", False, "active（默认）；没有活性时填 not_detected / inactive / censored / failed_expression / failed_purification"),
    ("reason", False, "没有活性或失败的原因"),
    ("detection_limit", False, "未检出 / 删失记录的检测限"),
    ("fit_model", False, "auto（默认）/ michaelis_menten / substrate_inhibition"),
    ("source_file", True, "原始文件名"),
    ("source_locator", False, "原始文件内的位置（工作表、行）"),
    ("measurement_article_doi", False, "首次测量文章的 DOI（通用池必填）"),
    ("publication_date", False, "首次测量文章的发表日期（通用池必填，2023-01-01 起）"),
    ("dataset_url", False, "数据集或稳定记录链接"),
    ("license", False, "测量表许可：CC0 或 CC-BY-4.0（通用池必填）"),
    ("measured_on", False, "测定日期"),
    ("operator", True, "实验员"),
    ("notes", False, "备注"),
)
#: Columns that only make sense when the experimenter reports fitted numbers.
FITTED_FIELDS: tuple[tuple[str, bool, str], ...] = (
    ("kcat (s^-1)", True, "已拟合的 kcat；没有活性时留空并填 status"),
    ("kcat_error", False, "kcat 的误差"),
    ("Km (uM)", True, "拟合的 Km"),
    ("km_error", False, "Km 的误差"),
    ("s_max (uM)", True, "本次使用的最高底物浓度；须 ≥ 5 × Km"),
    ("n_nonzero_points", False, "非零底物浓度的点数，要求 ≥ 8"),
    ("consumption_percent", False, "初速窗内的底物消耗（%），要求 ≤ 10"),
    ("timepoints_in_window", False, "线性窗内的时间点数，要求 ≥ 4"),
    ("technical_cv_percent", False, "技术重复 CV（%），要求 ≤ 15"),
)
#: What a rates upload can report about the window its rates came from. Left
#: empty, the two gates still pass for the working model and only the formal
#: protocol holds the record back.
RATES_FIELDS: tuple[tuple[str, bool, str], ...] = (
    ("consumption_percent", False, "初速窗内的底物消耗（%），由读数估算；要求 ≤ 10"),
    ("timepoints_in_window", False, "线性窗内的时间点数；要求 ≥ 4"),
)
#: The first ``_ASSAY_COLUMNS`` record columns come before the reported values,
#: the rest after them, so that reported numbers sit next to the assay they
#: came from.
_ASSAY_COLUMNS = 17

DEFAULTS: tuple[tuple[str, str, str], ...] = (
    ("campaign_id", "ADH-C4-OH", "campaign 编号；同一 campaign 必须同底物、同条件"),
    ("program", "hda_specialist", "项目线：hda_specialist 或 temporal_pool"),
    ("lane", "learning", "数据流：learning（进工作模型）或 locked（基准锁定）"),
    ("ph", "7.5", "测定 pH"),
    ("temperature_c", "30", "测定温度（°C）"),
    ("buffer", "50 mM Tris-HCl", "缓冲液"),
    ("additives", "", "固定组分及浓度，如 100 mM NaCl、0.5% DMSO"),
    ("cofactor", "", "辅因子，如 NAD+"),
    ("cofactor_conc", "", "辅因子浓度"),
    ("readout", "NADH 340 nm", "读出方式"),
    ("instrument", "", "仪器"),
)
RAW_DEFAULTS: tuple[tuple[str, str, str], ...] = (
    ("time_unit", "s", "时间序列的时间单位：s / min / h"),
    ("conc_unit", "uM", "底物与产物浓度的单位"),
    ("conversion_kind", "identity", "信号换算：identity（信号即浓度）/ extinction（吸光度）/ standard_curve（标准曲线）"),
    ("epsilon_M_cm", "6220", "extinction 时的摩尔消光系数；NAD(P)H 在 340 nm 为 6220"),
    ("path_cm", "1", "extinction 时的光程（cm）"),
)

RATES_HEADER = ("measurement_id", "substrate_conc (uM)", "rate (uM/min)", "replicate")
PLATE_HEADER = ("well", "measurement_id", "substrate_conc", "role")


def example_rate(concentration: float) -> float:
    """Initial rate of the worked example at one substrate concentration, uM/min.

    中文：示例测量在某一底物浓度下的初速（uM/min）。
    """
    vmax = EXAMPLE_KCAT * EXAMPLE_ENZYME * 60.0 / 1000.0   # nM/s -> uM/min
    return vmax * concentration / (EXAMPLE_KM + concentration)


def _reading_noise(index: int) -> float:
    """Deterministic plate-reader noise of a few thousandths of a uM.

    中文：几个千分之一 uM 的确定性读数噪声。
    """
    return 0.0 if index == 0 else ((index * 7) % 5 - 2) * 0.004


def _example_wells() -> list[tuple[str, float | None, str]]:
    """Every well of the example plate as ``(well, concentration, role)``.

    Row A and row B hold the eight concentrations in duplicate; H1 is the
    blank and H2 the zero-substrate control.

    中文：示例板上的每个孔：(孔位, 浓度, 类型)。A、B 两行是八个浓度的双孔，
    H1 是空白，H2 是零浓度对照。
    """
    wells = []
    for row in sorted(_REPLICATE_FACTOR):
        wells += [(f"{row}{position}", concentration, "reaction")
                  for position, concentration in enumerate(EXAMPLE_CONCS, start=1)]
    wells += [("H1", None, "blank"), ("H2", None, "zero_control")]
    return wells


def _example_series() -> dict[str, list[float]]:
    """Product concentration of every well at every reading, in uM.

    中文：每个孔在每个读数点的产物浓度（uM）。
    """
    blank = [round(0.012 + 0.0002 * index, 4) for index in range(len(EXAMPLE_TIMES))]
    series: dict[str, list[float]] = {"H1": blank, "H2": blank}
    for well, concentration, _ in _example_wells():
        if concentration is None:
            continue
        rate = example_rate(concentration) * _REPLICATE_FACTOR[well[0]]
        series[well] = [round(rate * second / 60.0 + _reading_noise(index), 3)
                        for index, second in enumerate(EXAMPLE_TIMES)]
    return series


def example_rates() -> tuple[tuple[str, str, str, str], ...]:
    """The initial rates of the example plate as rows of the rates table.

    中文：示例板各孔的初速，即初速表的数据行。
    """
    rows = []
    for row in sorted(_REPLICATE_FACTOR):
        for concentration in EXAMPLE_CONCS:
            rate = example_rate(concentration) * _REPLICATE_FACTOR[row]
            rows.append((EXAMPLE_ID, str(concentration), f"{rate:.4f}", row))
    return tuple(rows)


def example_plate_map() -> tuple[tuple[str, str, str, str], ...]:
    """The example plate as rows of the plate map.

    中文：示例板，即板图的数据行。
    """
    return tuple(
        (well, "" if concentration is None and role == "blank" else EXAMPLE_ID,
         "" if concentration is None else str(concentration), role)
        for well, concentration, role in _example_wells())


def example_time_series() -> tuple[tuple[str, ...], tuple[tuple[str, ...], ...]]:
    """The example readings as ``(header, rows)`` of the time-series table.

    中文：示例读数，即时间序列表的 (表头, 数据行)。
    """
    series = _example_series()
    wells = [well for well, _, _ in _example_wells()]
    rows = tuple(
        (str(second),) + tuple(f"{series[well][index]:.3f}" for well in wells)
        for index, second in enumerate(EXAMPLE_TIMES))
    return ("time (s)",) + tuple(wells), rows


#: Example values by canonical field. A template row shows the format of every
#: column; it is never a real measurement and says so in its identifier.
_EXAMPLE: dict[str, str] = {
    "measurement_id": EXAMPLE_ID,
    "construct_id": "SCADH-01",
    "organism": "Saccharomyces cerevisiae",
    "sequence": EXAMPLE_SEQUENCE,
    "batch_id": "batch-01",
    "purity_percent": "95",
    "active_enzyme_conc": str(EXAMPLE_ENZYME),
    "denominator_method": "active_site_titration",
    "chain_confirmation_status": "confirmed",
    "chain_confirmation_method": "intact mass LC-MS",
    "substrate_name": "1-butanol",
    "substrate_smiles": "CCCCCO",
    "reaction": "butanol + NAD+ -> butanal + NADH",
    "kcat": str(EXAMPLE_KCAT),
    "kcat_error": "0.3",
    "km": str(EXAMPLE_KM),
    "km_error": "12",
    "s_max": str(EXAMPLE_CONCS[-1]),
    "n_nonzero_points": str(len(EXAMPLE_CONCS)),
    "source_file": "plate-01.xlsx",
    "source_locator": "记录!A2",
    "measured_on": "2026-12-10",
    "operator": "实验员姓名",
}
#: What the example reports about its fit and its window, by granularity. The
#: fitted example says which model it fitted; the rates example states the
#: consumption and window length of the raw plate it summarises.
_EXAMPLE_BY_MODE = {
    "fitted": {"fit_model": "michaelis_menten", "consumption_percent": "3",
               "timepoints_in_window": "6", "technical_cv_percent": "4"},
    "rates": {"fit_model": "auto", "consumption_percent": "9.8", "timepoints_in_window": "4"},
    "raw": {"fit_model": "auto"},
}

NOTES = (
    ("一、这份表怎么用", True),
    ("1. 「条件」表里填整块板或整批测量共用的信息；「记录」表一行一条测量。", False),
    ("2. 黄色示例行只用来示范格式（原样上传可以通过检查），请删掉后填自己的数据。", False),
    ("3. 表头不要改名；可以增删数据行、增减列。", False),
    ("4. 单位写在表头的括号里（如 Km (uM)）；换成别的单位可以直接改括号。", False),
    ("", False),
    ("二、系统会检查什么", True),
    ("• kcat 的分母必须是活性酶摩尔浓度（活性位点滴定等）；总蛋白（Bradford / BCA / A280）得到的只是表观值。", False),
    ("• 最高底物浓度须 ≥ 5 × Km；初速窗内底物消耗 ≤ 10%；线性窗内 ≥ 4 个时间点。", False),
    ("• 技术重复 CV ≤ 15%；正式入库还要求每个条件 ≥ 3 个独立蛋白批次、批间 kcat CV ≤ 25%。", False),
    ("• 没有活性、未检出、表达或纯化失败的行不要删：填 status 和原因，系统会保留。", False),
    ("• 通用动力学池（temporal_pool）还要求：首次测量文章 2023 年起、测量表 CC0 或 CC BY 4.0、与开发集零同源。", False),
    ("", False),
    ("三、字段说明", True),
)
RAW_NOTES = (
    ("四、原始时间序列", True),
    ("• 「板图」每孔一行：well、measurement_id、substrate_conc（单位见「条件」）、role（reaction / blank / standard / zero_control）。", False),
    ("• 「时间序列」第一列是时间，其余每孔一列，表头写孔位；每孔每个时间点恰好一个读数。", False),
    ("• 示例的信号就是浓度（uM）。读的是吸光度时，把「条件」里的 conversion_kind 改成 extinction 并填消光系数与光程；用标准曲线则改成 standard_curve 并加一张「标准曲线」表（concentration, signal）。", False),
    ("• 每个反应孔的线性初速窗由系统自动选取，上传后可以在图上手动调整。", False),
)


def _csv_bytes(header: tuple[str, ...], rows: tuple[tuple[str, ...], ...]) -> bytes:
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(header)
    writer.writerows(rows)
    return ("\ufeff" + buffer.getvalue()).encode("utf-8")


def _columns(mode: str) -> tuple[tuple[str, bool, str], ...]:
    """The record columns of one template, reported values placed after the assay.

    中文：一种模板的记录表各列；上报的数值列排在测定信息之后。
    """
    reported = {"fitted": FITTED_FIELDS, "rates": RATES_FIELDS, "raw": ()}[mode]
    return RECORD_FIELDS[:_ASSAY_COLUMNS] + reported + RECORD_FIELDS[_ASSAY_COLUMNS:]


def _defaults(mode: str) -> tuple[tuple[str, str, str], ...]:
    return DEFAULTS + (RAW_DEFAULTS if mode == "raw" else ())


def _record_row(mode: str) -> tuple[str, ...]:
    example = {**_EXAMPLE, **_EXAMPLE_BY_MODE[mode]}
    return tuple(str(example.get(str(ingest.field_for(name)), "")) for name, _, _ in _columns(mode))


def _tables(mode: str) -> list[tuple[str, tuple[str, ...], tuple[tuple[str, ...], ...]]]:
    """Every table of a template as (sheet name, header, rows).

    中文：模板里的每张表，形式为（工作表名, 表头, 数据行）。
    """
    tables = [
        ("说明", ("说明",), NOTES + (RAW_NOTES if mode == "raw" else ())),
        ("条件", ("字段", "值"), _defaults(mode)),
        ("记录", tuple(name for name, _, _ in _columns(mode)), (_record_row(mode),)),
    ]
    if mode == "rates":
        tables.append(("初速", RATES_HEADER, example_rates()))
    if mode == "raw":
        series_header, series_rows = example_time_series()
        tables += [("板图", PLATE_HEADER, example_plate_map()),
                   ("时间序列", series_header, series_rows)]
    return tables


def field_guide(mode: str) -> list[dict[str, Any]]:
    """Every template column with its canonical field, requirement, and meaning.

    中文：模板的每一列：规范字段、是否必填、含义。
    """
    return [{"header": name, "field": ingest.field_for(name),
             "required": "必填" if required else "选填", "meaning": meaning}
            for name, required, meaning in _columns(mode)]


def build_template(mode: str) -> tuple[bytes, str, str]:
    """Return ``(bytes, media_type, filename)`` for one upload granularity.

    中文：返回一种上传粒度的模板：(内容, 媒体类型, 文件名)。
    """
    if mode not in ingest.LEVELS:
        raise ingest.IngestError(
            f"unknown input level {mode!r}; expected one of {ingest.LEVELS}")
    tables = _tables(mode)
    try:
        import openpyxl  # optional dependency: absent on a minimal install
    except ImportError:
        return _zip_template(mode, tables), "application/zip", f"lab-template-{mode}.zip"
    workbook = openpyxl.Workbook()
    workbook.remove(workbook.active)
    for title, header, rows in tables:
        sheet = workbook.create_sheet(title)
        sheet.append(list(header))
        for row in rows:
            sheet.append([_cell(flag, cell)
                          for flag, cell in zip(_numeric_cells(title, header, row), row)])
        sheet.freeze_panes = "A2"
        for index, name in enumerate(header):
            width = max(12, min(46, len(str(name)) + 2))
            sheet.column_dimensions[openpyxl.utils.get_column_letter(index + 1)].width = width
        for cell in sheet[1]:
            cell.font = openpyxl.styles.Font(bold=True)
            cell.fill = openpyxl.styles.PatternFill("solid", fgColor="E9EDF1")
        for cell in sheet[2]:
            cell.fill = openpyxl.styles.PatternFill("solid", fgColor="FFF5DB")
        if title == "说明":
            sheet.column_dimensions["A"].width = 110
        if title == "条件":
            sheet.column_dimensions["A"].width = 28
            sheet.column_dimensions["B"].width = 46
    guide = workbook.create_sheet("字段说明")
    guide.append(("表头", "字段", "要求", "说明"))
    for index, item in enumerate(field_guide(mode)):
        guide.append((item["header"], item["field"], item["required"], item["meaning"]))
        guide.cell(row=index + 2, column=4).alignment = openpyxl.styles.Alignment(wrap_text=True)
    guide.column_dimensions["A"].width = 28
    guide.column_dimensions["B"].width = 28
    guide.column_dimensions["C"].width = 8
    guide.column_dimensions["D"].width = 80
    guide.freeze_panes = "A2"
    buffer = io.BytesIO()
    workbook.save(buffer)
    return buffer.getvalue(), (
        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"), f"lab-template-{mode}.xlsx"


def _numeric_cells(title: str, header: tuple[str, ...], row: Sequence[str]) -> list[bool]:
    """Which cells of one row hold numbers, by the field each cell's column names.

    The time series is recognised by its first column and the defaults table
    by its title, since there the second column means whatever field the first
    one names.

    中文：一行里哪些单元格是数字。时间序列按首列识别，条件表按表名识别，
    因为条件表第二列的含义由第一列的字段决定。
    """
    if header and header[0] == "time (s)":
        return [True] * len(row)
    if title == "条件":
        return [False, ingest.field_for(row[0]) in ingest.NUMERIC_FIELDS]
    return [ingest.field_for(name) in ingest.NUMERIC_FIELDS for name in header]


def _cell(numeric: bool, value: Any) -> Any:
    """One workbook cell: a number when the column is numeric, else text.

    中文：一个工作簿单元格：数字列写数字，其余写文本。
    """
    if value is None or value == "":
        return None
    if numeric:
        try:
            number = float(str(value))
        except ValueError:
            return value
        return int(number) if number.is_integer() else number
    return value


def _zip_template(mode: str, tables: list[tuple[str, tuple[str, ...], tuple[tuple[str, ...], ...]]]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for title, header, rows in tables:
            archive.writestr(f"{title}.csv", _csv_bytes(header, rows))
        archive.writestr("字段说明.csv", _csv_bytes(
            ("表头", "字段", "要求", "说明"),
            tuple((item["header"], item["field"], item["required"], item["meaning"])
                  for item in field_guide(mode))))
    return buffer.getvalue()
