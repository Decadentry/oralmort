import numpy as np
import pytest

from oralmort.power import expected_events, interaction_power


def test_expected_events():
    d0, d1 = expected_events(1000, 0.5, 0.2, 1.0)
    assert d0 == pytest.approx(100) and d1 == pytest.approx(100)
    _, d1b = expected_events(1000, 0.5, 0.2, 0.5)
    assert d1b < 100


def test_power_monotone_in_n_and_effect():
    p1 = interaction_power(2000, 0.5, 0.5, 0.1, 0.8, 0.7)["power"]
    p2 = interaction_power(20000, 0.5, 0.5, 0.1, 0.8, 0.7)["power"]
    p3 = interaction_power(20000, 0.5, 0.5, 0.1, 0.8, 0.5)["power"]
    assert p1 < p2 < p3
    null = interaction_power(5000, 0.5, 0.5, 0.1, 0.8, 1.0)["power"]
    assert null == pytest.approx(0.05, abs=1e-9)


def test_detectable_ratio_gives_80_percent_power():
    r = interaction_power(9676, 0.5, 0.5, 0.108, 0.8, 0.9)
    target = r["detectable_ratio_80"]
    # power at the detectable ratio is about 0.8 (variance changes slightly with the ratio)
    p = interaction_power(9676, 0.5, 0.5, 0.108, 0.8, target)["power"]
    assert 0.7 < p < 0.9


def test_power_matches_simulation_roughly():
    import pandas as pd
    from lifelines import CoxPHFitter

    rng = np.random.default_rng(3)
    n, reps, hits = 3000, 40, 0
    for _ in range(reps):
        a = rng.binomial(1, 0.5, n)
        m = rng.binomial(1, 0.5, n)
        loghr = np.log(0.8) * a + np.log(0.6) * a * m
        lam = -np.log(1 - 0.3) / 6.0
        t = rng.exponential(1 / (lam * np.exp(loghr)))
        died = (t <= 6.0).astype(float)
        df = pd.DataFrame({"a": a, "m": m, "am": a * m, "t": np.minimum(t, 6.0), "d": died})
        c = CoxPHFitter().fit(df, "t", "d")
        hits += c.summary.loc["am", "p"] < 0.05
    analytic = interaction_power(n, 0.5, 0.5, 0.3, 0.8, 0.6)["power"]
    assert abs(hits / reps - analytic) < 0.25


@pytest.mark.parametrize("kw", [dict(p_moderator=0), dict(ratio_of_hrs=0), dict(alpha=1.5)])
def test_power_invalid(kw):
    args = dict(n=1000, p_exposed=0.5, p_moderator=0.5, risk_unexposed=0.1, hr_reference=0.8, ratio_of_hrs=0.8)
    args.update(kw)
    with pytest.raises(ValueError):
        interaction_power(**args)
