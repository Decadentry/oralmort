"""Weighted Cox models (lifelines) with cluster-robust variance, for IPW and covariate-adjusted analyses."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd

from .ipw import balance_table, design_matrix, propensity_scores, stabilized_weights


def _fit(frame: pd.DataFrame, duration: str, event: str, weights: str | None, cluster: str | None):
    from lifelines import CoxPHFitter

    cph = CoxPHFitter(penalizer=0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cph.fit(frame, duration_col=duration, event_col=event, weights_col=weights, cluster_col=cluster,
                robust=True)
    return cph


def cox_hr(df: pd.DataFrame, exposure: str, duration: str = "months", event: str = "died",
           covariates: list[str] | None = None, weights: np.ndarray | None = None,
           cluster: str | None = None) -> dict:
    """HR for a 0/1 exposure from a weighted Cox model, optionally adjusted for covariates.

    Robust (sandwich) variance, clustered when `cluster` is a column name.
    """
    cols = [exposure] + list(covariates or [])
    x = design_matrix(df, cols) if covariates else df[[exposure]].astype(float)
    # drop constant columns (e.g. a missing level that does not occur)
    x = x.loc[:, x.std(ddof=0) > 0]
    if exposure not in x.columns:
        raise ValueError(f"exposure {exposure!r} is constant")
    frame = x.copy()
    frame[duration] = df[duration].to_numpy(float)
    frame[event] = df[event].to_numpy(float)
    wcol = None
    if weights is not None:
        frame["_w"] = np.asarray(weights, float)
        wcol = "_w"
    ccol = None
    if cluster is not None:
        frame["_cl"] = df[cluster].astype(str).to_numpy()
        ccol = "_cl"
    cph = _fit(frame, duration, event, wcol, ccol)
    b = float(cph.params_[exposure])
    se = float(cph.standard_errors_[exposure])
    return {"hr": math.exp(b), "lower": math.exp(b - 1.959964 * se), "upper": math.exp(b + 1.959964 * se),
            "log_hr": b, "se": se, "p": float(cph.summary.loc[exposure, "p"]),
            "n": int(len(frame)), "events": float(frame[event].sum())}


def ipw_cox(df: pd.DataFrame, exposure: str, covariates: list[str], duration: str = "months", event: str = "died",
            survey_weight: str | None = None, cluster: str | None = None,
            truncate: tuple[float, float] | None = (0.01, 0.99)) -> dict:
    """IPW Cox: stabilised ATE weights from a logistic propensity model, times the survey weight if given."""
    bw = None if survey_weight is None else df[survey_weight].to_numpy(float)
    ps = propensity_scores(df, exposure, covariates, weights=bw)
    a = df[exposure].to_numpy(float)
    sw = stabilized_weights(a, ps, truncate=truncate, base_weights=bw)
    w = sw if bw is None else sw * bw / np.mean(bw)
    res = cox_hr(df, exposure, duration, event, weights=w, cluster=cluster)
    bal = balance_table(df, exposure, covariates, weights=w)
    bal_u = balance_table(df, exposure, covariates, weights=bw)
    res.update({
        "exposed": int(a.sum()),
        "prevalence_weighted": float(np.sum((bw if bw is not None else 1) * a) / np.sum(bw if bw is not None else np.ones_like(a))),
        "max_abs_smd_before": float(bal_u["smd_weighted"].abs().max()),
        "max_abs_smd_after": float(bal["smd_weighted"].abs().max()),
        "ps_range": [float(ps.min()), float(ps.max())],
        "weight_max": float(sw.max()),
    })
    return res
