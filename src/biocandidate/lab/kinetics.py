"""Initial-rate extraction and Michaelis-Menten fitting for uploaded measurements.

Pure numerical helpers on plain numbers: no torch and no model contact, so the
feedback a wet-lab user sees after upload is computed identically on any
machine. Three entry points mirror the three upload granularities:

* :func:`initial_rate_window` and :func:`process_plate` turn raw instrument
  time series into initial rates (longest window that is linear, has a
  significant positive slope, and consumes at most ``max_consumption`` of the
  substrate);
* :func:`fit_rates` fits Michaelis-Menten (optionally substrate inhibition) to
  an initial-rate table;
* :func:`kcat_from_vmax` converts Vmax and the active-enzyme concentration to
  kcat in s^-1.

中文：上传测量的初速提取与 Michaelis-Menten 拟合。纯数值实现，不接触 torch
与模型；分别对应三种上传粒度：原始时间序列、初速表、已拟合值。
"""

from __future__ import annotations

import math
import re
from dataclasses import asdict, dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np

# --- units -------------------------------------------------------------------

_AMOUNT = {"pm": 1e-12, "nm": 1e-9, "um": 1e-6, "mm": 1e-3, "m": 1.0}
_TIME = {
    "s": 1.0, "sec": 1.0, "secs": 1.0, "second": 1.0, "seconds": 1.0,
    "min": 60.0, "mins": 60.0, "minute": 60.0, "minutes": 60.0,
    "h": 3600.0, "hr": 3600.0, "hrs": 3600.0, "hour": 3600.0, "hours": 3600.0,
}
AMOUNT_UNITS = sorted(_AMOUNT)
TIME_UNITS = "s / min / h"
_PER_TIME = re.compile(r"^(?:1/(?P<slash>[a-z]+)|(?P<caret>[a-z]+)\^-?1)$")


@dataclass(frozen=True)
class Unit:
    """A parsed measurement unit.

    ``amount`` multiplies the numeric value to molar (1.0 when the unit carries
    no amount part); ``per_time`` is the length in seconds of the time part
    when the unit is "per time", else ``None``.

    中文：解析后的测量单位。amount 为换算到摩尔的系数（无物质量部分时为 1.0）；
    per_time 为「每单位时间」中时间部分的秒数，否则为 None。
    """

    amount: float
    per_time: float | None
    text: str

    @property
    def is_rate(self) -> bool:
        return self.per_time is not None


def _normalize_unit(text: Any) -> str:
    raw = str(text or "").strip().lower()
    for old, new in (("µ", "u"), ("μ", "u"), ("⁻¹", "^-1"), ("⁻", "^-"), ("¹", "1"),
                     ("°", ""), (" ", ""), ("·", ""), ("−", "-")):
        raw = raw.replace(old, new)
    return raw


def parse_unit(text: Any) -> Unit:
    """Parse a concentration, time^-1, or concentration/time unit.

    中文：解析浓度、每单位时间或「浓度/时间」单位。
    """
    raw = _normalize_unit(text)
    if not raw:
        raise ValueError("unit is empty")
    match = _PER_TIME.match(raw)
    if match:
        name = match.group("slash") or match.group("caret")
        if name in _TIME:
            return Unit(1.0, _TIME[name], str(text).strip())
        raise ValueError(f"unknown time unit in {text!r}; expected one of {TIME_UNITS}")
    if "/" in raw:
        amount_name, _, time_name = raw.partition("/")
        if amount_name in _AMOUNT and time_name in _TIME:
            return Unit(_AMOUNT[amount_name], _TIME[time_name], str(text).strip())
        raise ValueError(f"unsupported unit {text!r}; expected <{AMOUNT_UNITS}>/<{TIME_UNITS}>")
    if raw in _AMOUNT:
        return Unit(_AMOUNT[raw], None, str(text).strip())
    raise ValueError(f"unsupported unit {text!r}; expected one of {AMOUNT_UNITS}")


def parse_time_unit(text: Any) -> float:
    """Return the length in seconds of a bare time unit.

    中文：返回单独时间单位的秒数。
    """
    raw = _normalize_unit(text)
    if raw not in _TIME:
        raise ValueError(f"unknown time unit {text!r}; expected one of {TIME_UNITS}")
    return _TIME[raw]


# --- regression helpers ------------------------------------------------------


@dataclass(frozen=True)
class LineFit:
    """Ordinary least squares of y on x with the slope's standard error.

    中文：y 对 x 的最小二乘直线及斜率标准误。
    """

    slope: float
    intercept: float
    slope_se: float
    r2: float
    n: int


def linear_regression(x: Sequence[float], y: Sequence[float]) -> LineFit:
    """Fit y = intercept + slope * x.

    中文：拟合 y = intercept + slope * x。
    """
    xs = np.asarray(x, dtype=float)
    ys = np.asarray(y, dtype=float)
    if xs.shape != ys.shape or xs.size < 2:
        raise ValueError("linear regression needs at least two paired points")
    if not np.isfinite(xs).all() or not np.isfinite(ys).all():
        raise ValueError("linear regression inputs must be finite")
    mean_x = float(xs.mean())
    mean_y = float(ys.mean())
    sxx = float(((xs - mean_x) ** 2).sum())
    if sxx <= 0:
        raise ValueError("x values are not distinct")
    slope = float(((xs - mean_x) * (ys - mean_y)).sum() / sxx)
    intercept = mean_y - slope * mean_x
    residual = ys - (intercept + slope * xs)
    degrees = xs.size - 2
    variance = float((residual ** 2).sum()) / degrees if degrees > 0 else float("nan")
    slope_se = math.sqrt(variance / sxx) if degrees > 0 else float("nan")
    sst = float(((ys - mean_y) ** 2).sum())
    r2 = 1.0 - float((residual ** 2).sum()) / sst if sst > 0 else 0.0
    return LineFit(slope, intercept, slope_se, r2, int(xs.size))


def replicate_stats(values: Iterable[float]) -> dict[str, float | int | None]:
    """Mean, sample standard deviation, and percent CV of replicates.

    中文：重复值的均值、样本标准差与百分比 CV。
    """
    array = np.asarray([float(value) for value in values], dtype=float)
    array = array[np.isfinite(array)]
    count = int(array.size)
    if count == 0:
        return {"n": 0, "mean": None, "sd": None, "cv_percent": None}
    mean = float(array.mean())
    sd = float(array.std(ddof=1)) if count > 1 else None
    cv = 100.0 * sd / abs(mean) if sd is not None and mean != 0 else None
    return {"n": count, "mean": mean, "sd": sd, "cv_percent": cv}


# --- initial-rate window -----------------------------------------------------


@dataclass
class Window:
    """The linear initial-rate window chosen for one progress curve.

    Indices are inclusive positions into the input arrays. ``consumption`` is
    the fraction of the starting substrate consumed by the end of the window
    (``None`` when the substrate concentration is unknown).

    中文：一条进度曲线选出的线性初速窗。下标为含端点的输入位置；
    consumption 为窗末底物消耗比例（底物浓度未知时为 None）。
    """

    start: int
    end: int
    slope: float
    intercept: float
    slope_se: float
    r2: float
    n_points: int
    consumption: float | None
    valid: bool
    reason: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


#: Why a window was refused, in the words the feedback page shows.
WINDOW_REASONS = {
    "slope_not_positive": "斜率不为正",
    "slope_not_significant": "斜率不显著（信号弱于噪声）",
    "not_linear": "这段曲线不线性",
    "curvature": "窗末已经弯曲",
    "consumption_exceeded": "窗内底物消耗超过上限",
    "too_short": "合格的窗口太短",
}


def _window_at(
    times: np.ndarray, product: np.ndarray, start: int, end: int, substrate: float | None
) -> tuple[LineFit, float | None]:
    fit = linear_regression(times[start:end + 1], product[start:end + 1])
    consumption = None
    if substrate:
        consumption = (float(product[end]) - float(product[start])) / substrate
    return fit, consumption


def _rejection(fit: LineFit, consumption: float | None, r2_min: float,
               max_consumption: float, signal_noise: float,
               local: float | None = None, local_tolerance: float = 0.10) -> str | None:
    if fit.slope <= 0:
        return "slope_not_positive"
    if not math.isfinite(fit.slope_se) or fit.slope < signal_noise * fit.slope_se:
        return "slope_not_significant"
    if fit.r2 < r2_min:
        return "not_linear"
    # R^2 alone barely reacts to one flattening point at the end of a long line,
    # so the local slope over the last few points must also track the window slope.
    if local is not None and not (
            (1.0 - local_tolerance) * fit.slope <= local <= (1.0 + local_tolerance) * fit.slope):
        return "curvature"
    if consumption is not None and consumption > max_consumption:
        return "consumption_exceeded"
    return None


def initial_rate_window(
    times: Sequence[float],
    product: Sequence[float],
    *,
    substrate_conc: float | None = None,
    min_points: int = 4,
    max_consumption: float = 0.10,
    r2_min: float = 0.995,
    signal_noise: float = 3.0,
    max_start: int = 3,
    local_tolerance: float = 0.10,
    local_points: int = 3,
) -> Window:
    """Choose the longest linear window whose slope is a valid initial rate.

    The search tries each start index up to ``max_start`` (leading mixing
    artefacts are common) and keeps the longest prefix from that start in which
    the fit is linear, the slope is positive and at least ``signal_noise`` times
    its standard error, the local slope over the last ``local_points`` stays
    within ``local_tolerance`` of the window slope, and no more than
    ``max_consumption`` of the substrate has been used. Ties go to the earliest
    start. When no window qualifies the shortest window from index 0 is
    returned with ``valid`` false and the reason filled in.

    中文：选出斜率可作为初速的最长线性窗。逐一尝试起始位置（最多 max_start，
    以跳过混合伪影），保留同时满足以下条件的最长前缀：线性、斜率为正且显著、
    末端局部斜率与整窗斜率偏差不超过 local_tolerance、底物消耗不超过上限。
    无合格窗口时返回从 0 开始的最短窗，valid 为 False 并给出原因。
    """
    t = np.asarray(times, dtype=float)
    p = np.asarray(product, dtype=float)
    if t.shape != p.shape or t.ndim != 1:
        raise ValueError("times and product must be one-dimensional arrays of equal length")
    if t.size < 2 or not np.isfinite(t).all() or not np.isfinite(p).all():
        raise ValueError("times and product must be finite with at least two points")
    if np.any(np.diff(t) <= 0):
        raise ValueError("times must be strictly increasing")
    if substrate_conc is not None and substrate_conc < 0:
        raise ValueError("substrate_conc must not be negative")
    # options arrive from a request body as floats; these three count points
    min_points = max(2, int(min_points))
    max_start = max(0, int(max_start))
    local_points = max(2, int(local_points))
    count = int(t.size)
    shortest = min(min_points, count)
    fallback: Window | None = None
    best: tuple[int, int] | None = None
    best_window: Window | None = None
    last_start = min(max_start, count - shortest)
    for start in range(0, last_start + 1):
        for end in range(start + shortest - 1, count):
            fit, consumption = _window_at(t, p, start, end, substrate_conc)
            local = None
            if fit.n >= local_points >= 2:
                anchor = end - local_points + 1
                local = float((p[end] - p[anchor]) / (t[end] - t[anchor]))
            reason = _rejection(fit, consumption, r2_min, max_consumption, signal_noise,
                                local, local_tolerance)
            if reason is not None:
                if fallback is None and start == 0:
                    fallback = Window(start, end, fit.slope, fit.intercept, fit.slope_se,
                                      fit.r2, fit.n, consumption, False, reason)
                break
            if best is None or (fit.n, -start) > (best[1] - best[0] + 1, -best[0]):
                best = (start, end)
                best_window = Window(start, end, fit.slope, fit.intercept, fit.slope_se,
                                     fit.r2, fit.n, consumption, True, None)
    if best_window is not None and best is not None and best[1] - best[0] + 1 >= min_points:
        return best_window
    if fallback is None:
        fit, consumption = _window_at(t, p, 0, shortest - 1, substrate_conc)
        fallback = Window(0, shortest - 1, fit.slope, fit.intercept, fit.slope_se, fit.r2,
                          fit.n, consumption, False,
                          _rejection(fit, consumption, r2_min, max_consumption, signal_noise)
                          or "too_short")
    return fallback


# --- Michaelis-Menten --------------------------------------------------------


@dataclass
class MMFit:
    """Michaelis-Menten (or substrate-inhibition) fit of an initial-rate table.

    Parameters are reported in the units of the input: Vmax in the rate unit
    and Km in the concentration unit. ``curve`` holds fitted values for
    plotting and ``points`` the per-concentration means actually fitted.

    中文：初速表的 Michaelis-Menten（或底物抑制）拟合。参数沿用输入单位：
    Vmax 用速率单位，Km 用浓度单位。curve 为绘图用拟合值，points 为参与拟合的
    各浓度均值。
    """

    model: str
    vmax: float
    km: float
    vmax_se: float | None
    km_se: float | None
    ki: float | None = None
    r2: float | None = None
    rmse: float | None = None
    s_max: float | None = None
    s_max_over_km: float | None = None
    n_points: int = 0
    converged: bool = True
    message: str | None = None
    points: list[dict[str, Any]] = field(default_factory=list)
    curve: list[list[float]] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        ci = 1.96
        payload["vmax_ci95"] = (
            [self.vmax - ci * self.vmax_se, self.vmax + ci * self.vmax_se]
            if self.vmax_se is not None and math.isfinite(self.vmax_se) else None
        )
        payload["km_ci95"] = (
            [self.km - ci * self.km_se, self.km + ci * self.km_se]
            if self.km_se is not None and math.isfinite(self.km_se) else None
        )
        return payload


def _mm_shape(substrate: np.ndarray, km: float) -> np.ndarray:
    return substrate / (km + substrate)


def _profile_vmax(shape: np.ndarray, rates: np.ndarray) -> tuple[float, float]:
    denominator = float(shape @ shape)
    if denominator <= 0:
        return 0.0, float("inf")
    vmax = float(shape @ rates) / denominator
    residual = rates - vmax * shape
    return vmax, float(residual @ residual)


def _golden_section(loss, low: float, high: float, iterations: int = 80) -> float:
    """Minimise a unimodal loss on [low, high] without derivatives.

    中文：不用导数在 [low, high] 上最小化单峰损失。
    """
    ratio = (math.sqrt(5.0) - 1.0) / 2.0
    left = high - ratio * (high - low)
    right = low + ratio * (high - low)
    for _ in range(iterations):
        if loss(left) <= loss(right):
            high, right = right, left
            left = high - ratio * (high - low)
        else:
            low, left = left, right
            right = low + ratio * (high - low)
        if high - low <= 1e-12 * max(1.0, abs(high)):
            break
    return 0.5 * (low + high)


def _grid(low: float, high: float, count: int) -> np.ndarray:
    return np.exp(np.linspace(math.log(low), math.log(high), count))


def _fit_michaelis_menten(substrate: np.ndarray, rates: np.ndarray) -> MMFit:
    def loss(log_km: float) -> float:
        return _profile_vmax(_mm_shape(substrate, math.exp(log_km)), rates)[1]

    grid = _grid(float(substrate.min()) / 100.0, float(substrate.max()) * 100.0, 240)
    values = [loss(math.log(km)) for km in grid]
    index = int(np.argmin(values))
    low = grid[max(index - 1, 0)]
    high = grid[min(index + 1, grid.size - 1)]
    km = math.exp(_golden_section(loss, math.log(low), math.log(high)))
    shape = _mm_shape(substrate, km)
    vmax, sse = _profile_vmax(shape, rates)
    design = np.column_stack([shape, -vmax * substrate / (km + substrate) ** 2])
    se = _standard_errors(design, sse)
    return _finalize(MMFit("michaelis_menten", vmax, km, se[0], se[1]), substrate, rates, sse)


def _inhibition_shape(substrate: np.ndarray, km: float, ki: float) -> np.ndarray:
    return substrate / (km + substrate * (1.0 + substrate / ki))


def _fit_substrate_inhibition(substrate: np.ndarray, rates: np.ndarray) -> MMFit:
    cache: dict[tuple[int, int], float] = {}

    def evaluate(km: float, ki: float) -> float:
        return _profile_vmax(_inhibition_shape(substrate, km, ki), rates)[1]

    km_grid = _grid(float(substrate.min()) / 100.0, float(substrate.max()) * 10.0, 90)
    ki_grid = _grid(float(substrate.max()) / 10.0, float(substrate.max()) * 1000.0, 40)
    best = (float("inf"), float(km_grid[0]), float(ki_grid[0]))
    for i, km in enumerate(km_grid):
        for j, ki in enumerate(ki_grid):
            value = evaluate(float(km), float(ki))
            cache[(i, j)] = value
            if value < best[0]:
                best = (value, float(km), float(ki))
    km, ki = best[1], best[2]
    for _ in range(6):
        km = math.exp(_golden_section(
            lambda x, ki=ki: evaluate(math.exp(x), ki),
            math.log(km / 3.0), math.log(km * 3.0)))
        ki = math.exp(_golden_section(
            lambda x, km=km: evaluate(km, math.exp(x)),
            math.log(ki / 3.0), math.log(ki * 3.0)))
    shape = _inhibition_shape(substrate, km, ki)
    vmax, sse = _profile_vmax(shape, rates)
    denominator = km + substrate * (1.0 + substrate / ki)
    design = np.column_stack([
        shape,
        -vmax * substrate / denominator ** 2,
        vmax * substrate ** 2 / (ki ** 2 * denominator ** 2),
    ])
    se = _standard_errors(design, sse)
    fit = MMFit("substrate_inhibition", vmax, km, se[0], se[1], ki=ki)
    return _finalize(fit, substrate, rates, sse)


def _standard_errors(design: np.ndarray, sse: float) -> list[float | None]:
    count, width = design.shape
    degrees = count - width
    if degrees <= 0:
        return [None] * width
    try:
        covariance = np.linalg.inv(design.T @ design) * (sse / degrees)
    except np.linalg.LinAlgError:
        return [None] * width
    diagonal = np.diag(covariance)
    if not np.isfinite(diagonal).all() or (diagonal < 0).any():
        return [None] * width
    return [float(math.sqrt(value)) for value in diagonal]


def _finalize(fit: MMFit, substrate: np.ndarray, rates: np.ndarray, sse: float) -> MMFit:
    plain_model = fit.model == "michaelis_menten"

    def shape_of(values: np.ndarray) -> np.ndarray:
        if plain_model:
            return _mm_shape(values, fit.km)
        return _inhibition_shape(values, fit.km, fit.ki or float("inf"))

    sst = float(((rates - rates.mean()) ** 2).sum())
    fit.r2 = 1.0 - sse / sst if sst > 0 else None
    fit.rmse = math.sqrt(sse / substrate.size)
    fit.s_max = float(substrate.max())
    fit.s_max_over_km = fit.s_max / fit.km if fit.km > 0 else None
    fit.n_points = int(substrate.size)
    smooth = np.linspace(0.0, fit.s_max, 60)
    fitted = fit.vmax * shape_of(smooth)
    fit.curve = [[float(x), float(y)] for x, y in zip(smooth, fitted)]
    fit.points = [
        {"substrate_conc": float(s), "rate": float(observed), "fitted": float(model_value)}
        for s, observed, model_value in zip(substrate, rates, fit.vmax * shape_of(substrate))
    ]
    return fit


def _bic(sse: float, count: int, parameters: int) -> float:
    if sse <= 0 or count == 0:
        return float("-inf")
    return count * math.log(sse / count) + parameters * math.log(count)


def fit_rates(
    concentrations: Sequence[float],
    rates: Sequence[float],
    *,
    model: str = "auto",
) -> MMFit:
    """Fit initial rates against substrate concentrations.

    ``model`` is ``michaelis_menten``, ``substrate_inhibition``, or ``auto``;
    ``auto`` keeps the two-parameter model unless substrate inhibition lowers
    the BIC by at least ten. Duplicate concentrations are averaged before
    fitting; non-positive rates or concentrations are rejected.

    中文：用底物浓度拟合初速。model 可取 michaelis_menten、substrate_inhibition
    或 auto；auto 默认用两参数模型，仅当底物抑制使 BIC 至少下降 10 时才切换。
    重复浓度先取均值；非正的速率或浓度会被拒绝。
    """
    pairs = sorted((float(s), float(v)) for s, v in zip(concentrations, rates))
    if len(pairs) < 3:
        raise ValueError("at least three substrate concentrations are needed")
    substrate = np.asarray([pair[0] for pair in pairs])
    rates_array = np.asarray([pair[1] for pair in pairs])
    if not np.isfinite(substrate).all() or not np.isfinite(rates_array).all():
        raise ValueError("concentrations and rates must be finite")
    if (substrate <= 0).any():
        raise ValueError("concentrations must be positive; zero-substrate controls are blanks")
    if (rates_array <= 0).any():
        raise ValueError("rates must be positive; a non-positive rate is not an initial rate")
    grouped: dict[float, list[float]] = {}
    for s, v in pairs:
        grouped.setdefault(round(s, 9), []).append(v)
    substrate = np.asarray(sorted(grouped))
    means = np.asarray([float(np.mean(grouped[s])) for s in sorted(grouped)])
    plain = _fit_michaelis_menten(substrate, means)
    if model == "michaelis_menten":
        return plain
    if model not in ("auto", "substrate_inhibition"):
        raise ValueError(f"unknown fit model {model!r}")
    inhibited = _fit_substrate_inhibition(substrate, means)
    sse_plain = _profile_vmax(_mm_shape(substrate, plain.km), means)[1]
    sse_inhibited = _profile_vmax(
        _inhibition_shape(substrate, inhibited.km, inhibited.ki or float("inf")), means)[1]
    if model == "substrate_inhibition" or _bic(sse_plain, means.size, 2) - _bic(
            sse_inhibited, means.size, 3) >= 10.0:
        return inhibited
    return plain


def kcat_from_vmax(vmax: float, vmax_unit: Any, enzyme_conc: float, enzyme_unit: Any) -> float:
    """Return kcat in s^-1 from Vmax and the active-enzyme concentration.

    中文：由 Vmax 与活性酶浓度换算 s^-1 的 kcat。
    """
    rate = parse_unit(vmax_unit)
    enzyme = parse_unit(enzyme_unit)
    if not rate.is_rate or enzyme.per_time is not None:
        raise ValueError("Vmax must be a concentration per time and the enzyme a concentration")
    if vmax <= 0 or enzyme_conc <= 0:
        raise ValueError("Vmax and the active-enzyme concentration must be positive")
    vmax_molar_per_s = vmax * rate.amount / rate.per_time  # type: ignore[operator]
    enzyme_molar = enzyme_conc * enzyme.amount
    return vmax_molar_per_s / enzyme_molar


# --- plate processing --------------------------------------------------------


_ROLE_TEXT = {
    "reaction": "reaction", "react": "reaction", "sample": "reaction", "反应": "reaction",
    "blank": "blank", "no_enzyme": "blank", "noenzyme": "blank", "空白": "blank",
    "无酶": "blank", "standard": "standard", "std": "standard", "标准": "standard",
    "zero_control": "zero_control", "zero": "zero_control", "no_substrate": "zero_control",
    "零底物": "zero_control", "nosubstrate": "zero_control",
}
# Keys are compared after removing separators, so "zero-control" and "zero_control" agree.
ROLE_ALIASES = {re.sub(r"[\s_-]+", "", key): value for key, value in _ROLE_TEXT.items()}
ROLES = ("reaction", "blank", "standard", "zero_control")


def normalize_role(text: Any) -> str:
    """Map a free-text well role to one of :data:`ROLES`.

    中文：把自由文本的孔位角色归入 reaction / blank / standard / zero_control。
    """
    key = re.sub(r"[\s_-]+", "", _normalize_unit(text))
    role = ROLE_ALIASES.get(key)
    if role is None:
        raise ValueError(f"unknown well role {text!r}; expected one of {ROLES}")
    return role


def normalize_well(text: Any) -> str:
    """Uppercase a plate well name such as ``a01`` -> ``A01``.

    中文：规范化孔位名，如 a01 -> A01。
    """
    well = re.sub(r"[^A-Za-z0-9]", "", str(text or "")).upper()
    if not well:
        raise ValueError("well name is empty")
    return well


def make_conversion(
    spec: dict[str, Any] | None,
    *,
    conc_unit: Any = "uM",
    standard_points: Sequence[tuple[float, float]] | None = None,
) -> tuple[Any, dict[str, Any]]:
    """Build a function mapping raw signal to product concentration in ``conc_unit``.

    ``spec["kind"]`` is ``identity`` (the signal already is concentration),
    ``extinction`` (Beer-Lambert with ``epsilon_M_cm`` and ``path_cm``), or
    ``standard_curve`` (a linear fit of signal against ``standard_points``).

    中文：构造把原始信号换算为产物浓度（conc_unit 单位）的函数。支持 identity、
    extinction（比尔定律）与 standard_curve（标准曲线线性拟合）。
    """
    unit = parse_unit(conc_unit)
    kind = str((spec or {}).get("kind", "identity"))
    if kind == "identity":
        return (lambda values: np.asarray(values, dtype=float)), {"kind": "identity"}
    if kind == "extinction":
        epsilon = float(spec["epsilon_M_cm"])  # type: ignore[index]
        path = float(spec.get("path_cm", 1.0))  # type: ignore[union-attr]
        if epsilon <= 0 or path <= 0:
            raise ValueError("extinction coefficient and path length must be positive")

        def from_absorbance(values: np.ndarray) -> np.ndarray:
            return np.asarray(values, dtype=float) / (epsilon * path) / unit.amount

        return from_absorbance, {"kind": "extinction", "epsilon_M_cm": epsilon, "path_cm": path}
    if kind == "standard_curve":
        if not standard_points or len(standard_points) < 2:
            raise ValueError("a standard curve needs at least two standard wells")
        amounts = np.asarray([point[0] for point in standard_points], dtype=float)
        signals = np.asarray([point[1] for point in standard_points], dtype=float)
        fit = linear_regression(amounts, signals)
        if fit.slope <= 0:
            raise ValueError("standard curve signal does not increase with concentration")

        def from_signal(values: np.ndarray) -> np.ndarray:
            return (np.asarray(values, dtype=float) - fit.intercept) / fit.slope

        return from_signal, {
            "kind": "standard_curve", "slope": fit.slope, "intercept": fit.intercept,
            "r2": fit.r2, "points": [[float(a), float(s)] for a, s in standard_points],
        }
    raise ValueError(f"unknown conversion kind {kind!r}")


def _forced_window(
    times: np.ndarray, product: np.ndarray, substrate: Any, span: Sequence[int],
    options: dict[str, Any],
) -> Window | None:
    """Evaluate the window a user chose by hand against the same rules.

    中文：用同样的规则评估用户手选的窗口。
    """
    try:
        start, end = int(span[0]), int(span[1])
    except (TypeError, ValueError, IndexError) as error:
        raise ValueError(f"forced window {span!r} is not a (start, end) pair") from error
    if not 0 <= start < end < times.size:
        raise ValueError(f"forced window ({start}, {end}) is outside the curve")
    fit, consumption = _window_at(times, product, start, end, None if substrate is None else float(substrate))
    local = None
    local_points = int(options.get("local_points", 3))
    if fit.n >= local_points >= 2:
        anchor = end - local_points + 1
        local = float((product[end] - product[anchor]) / (times[end] - times[anchor]))
    reason = _rejection(
        fit, consumption, float(options.get("r2_min", 0.995)),
        float(options.get("max_consumption", 0.10)), float(options.get("signal_noise", 3.0)),
        local, float(options.get("local_tolerance", 0.10)))
    if reason is None and fit.n < int(options.get("min_points", 4)):
        reason = "too_short"
    return Window(start, end, fit.slope, fit.intercept, fit.slope_se, fit.r2, fit.n,
                  consumption, reason is None, reason)


def _round_series(values: np.ndarray, digits: int = 6) -> list[float]:
    return [round(float(value), digits) for value in values]


def process_plate(
    times: Sequence[float],
    series: dict[str, Sequence[float]],
    plate_map: Sequence[dict[str, Any]],
    *,
    time_unit: Any = "s",
    conc_unit: Any = "uM",
    conversion: dict[str, Any] | None = None,
    window: dict[str, Any] | None = None,
    forced: dict[str, Sequence[int]] | None = None,
) -> dict[str, Any]:
    """Turn one plate of raw progress curves into initial rates.

    Blank wells are averaged per time point and subtracted from every reaction
    well. Standard wells define a standard curve when ``conversion.kind`` is
    ``standard_curve``. Each reaction well gets its own initial-rate window;
    rates are returned in uM/min together with the per-well diagnostics the
    page needs to draw the curves. ``forced`` maps a well to the ``(start,
    end)`` indices a user chose by hand; such a window is still tested against
    every rule, so a hand-picked window that consumes too much substrate is
    reported as invalid rather than accepted.

    中文：把一块板的原始进度曲线变成初速。空白孔按时间点取均值后从各反应孔扣除；
    标准孔在 standard_curve 模式下定义标准曲线。每个反应孔单独选线性初速窗；
    速率以 uM/min 返回，并附页面画图所需的逐孔诊断信息。forced 可指定某个孔的
    (start, end) 下标；手动选的窗仍要过全部规则，不会因为是人选的就放行。
    """
    time_seconds = parse_time_unit(time_unit)
    display_times = np.asarray(times, dtype=float)
    t = display_times * time_seconds  # every slope is taken per second
    if t.ndim != 1 or t.size < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
        raise ValueError("time column must be finite and strictly increasing")
    amount = parse_unit(conc_unit).amount
    window_options = dict(window or {})
    warnings: list[str] = []
    specs = [dict(entry) for entry in plate_map]
    for spec in specs:
        spec["well"] = normalize_well(spec.get("well"))
        spec["role"] = normalize_role(spec.get("role", "reaction"))
    by_well = {spec["well"]: spec for spec in specs}
    if len(by_well) != len(specs):
        raise ValueError("plate map repeats a well")
    unknown = sorted(set(series) - set(by_well))
    if unknown:
        raise ValueError(f"time series has wells missing from the plate map: {unknown[:6]}")
    missing = sorted(set(by_well) - set(series))
    if missing:
        raise ValueError(f"plate map has wells missing from the time series: {missing[:6]}")
    lengths = {well: len(values) for well, values in series.items()}
    if set(lengths.values()) != {int(t.size)}:
        raise ValueError("every well must have exactly one value per time point")

    def raw(well: str) -> np.ndarray:
        return np.asarray(series[well], dtype=float)

    standards = [(spec, raw(spec["well"])) for spec in specs if spec["role"] == "standard"]
    standard_points = [
        (float(spec["substrate_conc"]), float(values.mean()))
        for spec, values in standards
        if spec.get("substrate_conc") is not None
    ]
    convert, conversion_report = make_conversion(
        conversion, conc_unit=conc_unit, standard_points=standard_points)
    if conversion_report["kind"] == "standard_curve" and not standard_points:
        raise ValueError("standard_curve conversion needs standard wells with a concentration")
    if not any(spec["role"] == "blank" for spec in specs):
        warnings.append("plate has no blank well: no blank subtraction was applied")

    blank_mean = None
    blank_wells = [raw(spec["well"]) for spec in specs if spec["role"] == "blank"]
    if blank_wells:
        blank_mean = convert(np.mean(np.vstack(blank_wells), axis=0))

    wells: list[dict[str, Any]] = []
    rates: list[dict[str, Any]] = []
    for spec in specs:
        if spec["role"] == "standard":
            continue
        product = convert(raw(spec["well"]))
        if blank_mean is not None:
            product = product - blank_mean
        product = product - product[0]
        substrate = spec.get("substrate_conc")
        hand_picked = spec["well"] in (forced or {})
        chosen = None
        if hand_picked:
            chosen = _forced_window(t, product, substrate, forced[spec["well"]], window_options)
        if chosen is None:
            chosen = initial_rate_window(
                t, product, substrate_conc=None if substrate is None else float(substrate),
                **window_options)
        entry = {
            "well": spec["well"],
            "measurement_id": spec.get("measurement_id"),
            "role": spec["role"],
            "replicate": spec.get("replicate"),
            "substrate_conc": None if substrate is None else float(substrate),
            "conc_unit": str(conc_unit),
            "window": chosen.as_dict(),
            # who chose the window: a refused hand-picked one is not held
            # against the record the way a refused automatic one is
            "chosen_by": "user" if hand_picked else "auto",
            "times": _round_series(display_times),
            "product": _round_series(product),
        }
        wells.append(entry)
        if spec["role"] != "reaction" or substrate is None:
            continue
        if not chosen.valid:
            warnings.append(f"well {spec['well']} has no valid initial-rate window "
                            f"({chosen.reason})")
            continue
        rate = {
            **entry,
            # slope is conc_unit per second because t is in seconds
            "rate_uM_min": chosen.slope * amount / 1e-6 * 60.0,
            "slope_conc_per_s": chosen.slope,
        }
        rates.append(rate)

    grouped: dict[tuple[Any, float], list[dict[str, Any]]] = {}
    for rate in rates:
        grouped.setdefault((rate["measurement_id"], rate["substrate_conc"]), []).append(rate)
    summary = []
    for (measurement_id, substrate), rows in sorted(
            grouped.items(), key=lambda item: (str(item[0][0]), item[0][1])):
        stats = replicate_stats([row["rate_uM_min"] for row in rows])
        summary.append({
            "measurement_id": measurement_id,
            "substrate_conc": float(substrate),
            "rate_uM_min": stats["mean"],
            "sd": stats["sd"],
            "cv_percent": stats["cv_percent"],
            "n": stats["n"],
            "wells": [row["well"] for row in rows],
        })
    return {
        "rates": rates,
        "summary": summary,
        "wells": wells,
        "conversion": conversion_report,
        "blank": None if blank_mean is None else {
            "wells": [spec["well"] for spec in specs if spec["role"] == "blank"],
            "slope": float(linear_regression(t, blank_mean).slope) if blank_mean.size >= 2 else None,
        },
        "conc_unit": str(conc_unit),
        "time_unit": str(time_unit),
        "warnings": warnings,
    }


def fit_from_summary(
    summary: Sequence[dict[str, Any]],
    *,
    measurement_id: Any,
    enzyme_conc: float | None,
    enzyme_unit: Any,
    model: str = "auto",
) -> dict[str, Any]:
    """Fit one measurement's per-concentration rates and derive kcat.

    中文：拟合同一测量各浓度的初速并推导 kcat。
    """
    rows = [row for row in summary if row["measurement_id"] == measurement_id]
    points = [
        {"substrate_conc": row["substrate_conc"], "rate": row["rate_uM_min"],
         "sd": row["sd"], "cv_percent": row["cv_percent"], "n": row["n"]}
        for row in rows
    ]
    if len(rows) < 3:
        return {"fit": None, "points": points, "kcat": None,
                "error": "fewer than three substrate concentrations with a valid rate"}
    fit = fit_rates([row["substrate_conc"] for row in rows],
                    [row["rate_uM_min"] for row in rows], model=model)
    kcat = None
    if enzyme_conc:
        kcat = kcat_from_vmax(fit.vmax, "uM/min", enzyme_conc, enzyme_unit)
    return {"fit": fit.as_dict(), "points": points, "kcat": kcat, "error": None}


def summarize_batches(kcats: Sequence[float]) -> dict[str, Any]:
    """Pool per-batch kcat values: geometric mean in log10 space and batch CV.

    中文：合并各批次 kcat：log10 空间几何均值与批间 CV。
    """
    stats = replicate_stats(kcats)
    values = [float(value) for value in kcats if math.isfinite(float(value)) and value > 0]
    if not values:
        return {**stats, "mean_log10": None}
    return {**stats, "mean_log10": float(np.mean(np.log10(values)))}
