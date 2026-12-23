"""Approximate power to detect effect modification of a hazard ratio by a binary moderator.

Uses the large-sample variance of a log hazard ratio, var ~ 1/d1 + 1/d0 (events per exposure group),
within each moderator stratum; the ratio of the two stratum HRs has variance equal to the sum.
"""

from __future__ import annotations

import math

from scipy.stats import norm


def expected_events(n: float, p_exposed: float, risk_unexposed: float, hr: float) -> tuple[float, float]:
    """Expected deaths among unexposed and exposed given a cumulative risk in the unexposed and an HR.

    Exposed risk = 1 - (1 - risk_unexposed)**hr (proportional hazards).
    """
    if not (0 < p_exposed < 1 and 0 < risk_unexposed < 1 and n > 0 and hr > 0):
        raise ValueError("need n > 0, 0 < p_exposed < 1, 0 < risk_unexposed < 1, hr > 0")
    r1 = 1.0 - (1.0 - risk_unexposed) ** hr
    return n * (1 - p_exposed) * risk_unexposed, n * p_exposed * r1


def interaction_power(n: int, p_exposed: float, p_moderator: float, risk_unexposed: float,
                      hr_reference: float, ratio_of_hrs: float, alpha: float = 0.05,
                      risk_unexposed_moderator: float | None = None) -> dict:
    """Power of a Wald test that the HR differs between moderator levels (HR_1 = HR_0 * ratio_of_hrs).

    Large-sample approximation on expected events; ignores any design effect of weighting (so it is optimistic for
    IPW analyses). `detectable_ratio_80` uses the standard error evaluated at `ratio_of_hrs` (approximate).
    """
    if not 0 < p_moderator < 1:
        raise ValueError("p_moderator must be in (0, 1)")
    if ratio_of_hrs <= 0 or not 0 < alpha < 1:
        raise ValueError("ratio_of_hrs must be > 0 and alpha in (0, 1)")
    r_mod = risk_unexposed if risk_unexposed_moderator is None else risk_unexposed_moderator
    d00, d01 = expected_events(n * (1 - p_moderator), p_exposed, risk_unexposed, hr_reference)
    d10, d11 = expected_events(n * p_moderator, p_exposed, r_mod, hr_reference * ratio_of_hrs)
    if min(d00, d01, d10, d11) < 1e-9:
        raise ValueError("expected events in a cell are essentially zero; check n and proportions")
    se = math.sqrt(1 / d00 + 1 / d01 + 1 / d10 + 1 / d11)
    z = abs(math.log(ratio_of_hrs)) / se
    zc = norm.ppf(1 - alpha / 2)
    power = norm.cdf(z - zc) + norm.cdf(-z - zc)
    mdr = math.exp(se * (zc + norm.ppf(0.8)))
    return {"events": [d00, d01, d10, d11], "se_log_ratio": se, "power": power,
            "detectable_ratio_80": 1 / mdr, "detectable_ratio_80_upper": mdr}
