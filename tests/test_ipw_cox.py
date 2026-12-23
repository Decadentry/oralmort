import numpy as np
import pandas as pd
import pytest

from oralmort.cox import cox_hr, ipw_cox
from oralmort.ipw import balance_table, design_matrix, propensity_scores, stabilized_weights


def simulate(n=3000, true_log_hr=0.0, seed=1):
    rng = np.random.default_rng(seed)
    health = rng.normal(size=n)  # confounder: healthier people floss more and die less
    group = rng.choice(["a", "b", "c"], size=n)
    p = 1 / (1 + np.exp(-(0.2 + 1.2 * health)))
    a = rng.binomial(1, p)
    rate = 0.01 * np.exp(-0.8 * health + true_log_hr * a)
    t = rng.exponential(1 / rate)
    c = rng.uniform(40, 100, size=n)
    return pd.DataFrame({"a": a, "health": health, "group": group, "months": np.minimum(t, c),
                         "died": (t <= c).astype(float), "cl": rng.integers(0, 30, n)})


def test_crude_is_confounded_and_ipw_removes_it():
    d = simulate()
    crude = cox_hr(d, "a")
    assert crude["hr"] < 0.7
    r = ipw_cox(d, "a", ["health", "group"], truncate=None)
    assert 0.85 < r["hr"] < 1.15
    assert r["max_abs_smd_after"] < 0.05 < r["max_abs_smd_before"]


def test_ipw_recovers_true_effect_and_covariate_adjustment_agrees():
    d = simulate(true_log_hr=np.log(0.6), seed=2)
    r = ipw_cox(d, "a", ["health"], cluster="cl")
    adj = cox_hr(d, "a", covariates=["health"])
    assert r["lower"] < 0.6 < r["upper"] or abs(r["hr"] - 0.6) < 0.1
    assert abs(adj["hr"] - 0.6) < 0.1


def test_stabilized_weights_mean_one_and_truncation():
    rng = np.random.default_rng(0)
    ps = rng.uniform(0.05, 0.95, 5000)
    a = rng.binomial(1, ps)
    w = stabilized_weights(a, ps, truncate=None)
    assert np.mean(w) == pytest.approx(1.0, abs=0.05)
    wt = stabilized_weights(a, ps, truncate=(0.05, 0.95))
    assert wt.max() <= w.max() and wt.min() >= w.min()


def test_propensity_errors():
    d = pd.DataFrame({"a": [0, 1, 2], "x": [1.0, 2.0, 3.0]})
    with pytest.raises(ValueError):
        propensity_scores(d, "a", ["x"])
    d["a"] = [1, 1, 1]
    with pytest.raises(ValueError):
        propensity_scores(d, "a", ["x"])
    with pytest.raises(KeyError):
        design_matrix(d, ["nope"])
    d2 = pd.DataFrame({"a": [0, 1], "x": [1.0, np.nan]})
    with pytest.raises(ValueError):
        design_matrix(d2, ["x"])


def test_balance_table_shape():
    d = simulate(500)
    t = balance_table(d, "a", ["health", "group"])
    assert list(t.columns) == ["covariate", "smd_unweighted", "smd_weighted"]
    assert len(t) == 3  # health + 2 dummies


def test_constant_exposure_in_cox():
    d = simulate(200)
    d["a"] = 1
    with pytest.raises(ValueError):
        cox_hr(d, "a", covariates=["health"])
