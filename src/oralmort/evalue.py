"""E-values (VanderWeele and Ding 2017) for hazard ratios and risk ratios.

For a hazard ratio with a common outcome (cumulative incidence above about 15% by the end of follow-up)
the HR is first converted to an approximate risk ratio, RR = (1 - 0.5**sqrt(HR)) / (1 - 0.5**sqrt(1/HR)).
With a rare outcome the HR is used as a risk ratio directly.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass


def _check_positive(x: float, name: str) -> float:
    x = float(x)
    if not math.isfinite(x) or x <= 0:
        raise ValueError(f"{name} must be a finite positive number, got {x!r}")
    return x


def hr_to_rr(hr: float, rare: bool = True) -> float:
    """Approximate risk ratio for a hazard ratio (identity when the outcome is rare)."""
    hr = _check_positive(hr, "hr")
    if rare:
        return hr
    if not 1e-12 <= hr <= 1e12:
        raise ValueError("hr outside the range supported by the common-outcome conversion (1e-12 to 1e12)")
    return (1.0 - 0.5 ** math.sqrt(hr)) / (1.0 - 0.5 ** math.sqrt(1.0 / hr))


def evalue_rr(rr: float) -> float:
    """E-value for a risk ratio point estimate (protective ratios are inverted first)."""
    rr = _check_positive(rr, "rr")
    if rr < 1:
        rr = 1.0 / rr
    return rr + math.sqrt(rr * (rr - 1.0))


@dataclass(frozen=True)
class EValue:
    estimate: float
    lower: float | None
    upper: float | None
    rr: float
    rr_ci_limit: float | None
    evalue_point: float
    evalue_ci: float | None
    rare: bool

    def to_dict(self) -> dict:
        return asdict(self)


def evalue_estimate(estimate: float, lower: float | None = None, upper: float | None = None,
                    rare: bool = True, kind: str = "hr") -> EValue:
    """E-value for an HR or RR and for the confidence limit closest to the null.

    If the confidence interval includes 1 the E-value for the interval is 1 (no confounding needed).
    """
    if kind not in {"hr", "rr"}:
        raise ValueError("kind must be 'hr' or 'rr'")
    est = _check_positive(estimate, "estimate")
    conv = (lambda v: hr_to_rr(v, rare)) if kind == "hr" else (lambda v: v)
    rr = conv(est)
    lim = None
    ev_ci = None
    if lower is not None and upper is not None:
        lo = _check_positive(lower, "lower")
        hi = _check_positive(upper, "upper")
        if not lo <= est <= hi:
            raise ValueError("expected lower <= estimate <= upper")
        if lo <= 1.0 <= hi:
            lim, ev_ci = 1.0, 1.0
        else:
            lim = conv(hi) if est < 1 else conv(lo)
            ev_ci = evalue_rr(lim)
    return EValue(est, lower, upper, rr, lim, evalue_rr(rr), ev_ci, rare if kind == "hr" else True)


def bounding_factor(rr_ud: float, rr_eu: float) -> float:
    """Ding-VanderWeele bounding factor B = RR_UD*RR_EU / (RR_UD + RR_EU - 1), both >= 1."""
    a = _check_positive(rr_ud, "rr_ud")
    b = _check_positive(rr_eu, "rr_eu")
    if a < 1 or b < 1:
        raise ValueError("rr_ud and rr_eu are confounder strengths and must be >= 1")
    return a * b / (a + b - 1.0)


def bias_adjusted(estimate: float, rr_ud: float, rr_eu: float) -> float:
    """Most conservative (towards the null) estimate after an unmeasured confounder of given strength.

    For a protective estimate (< 1) the estimate is multiplied by B; otherwise divided by B.
    """
    est = _check_positive(estimate, "estimate")
    b = bounding_factor(rr_ud, rr_eu)
    return est * b if est < 1 else est / b
