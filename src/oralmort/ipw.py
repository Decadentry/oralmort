"""Propensity scores, stabilised inverse probability weights and covariate balance."""

from __future__ import annotations

import numpy as np
import pandas as pd


def design_matrix(df: pd.DataFrame, covariates: list[str]) -> pd.DataFrame:
    """One-hot encode non-numeric covariates (first level dropped); numeric covariates are used as is."""
    missing = [c for c in covariates if c not in df.columns]
    if missing:
        raise KeyError(f"covariates not in data: {missing}")
    na = [c for c in covariates if df[c].isna().any()]
    if na:
        raise ValueError(f"covariates contain missing values: {na}")
    x = pd.get_dummies(df[covariates], drop_first=True, dtype=float)
    if x.isna().any().any():
        bad = list(x.columns[x.isna().any()])
        raise ValueError(f"covariates contain missing values: {bad}")
    return x


def _logistic(x: np.ndarray, y: np.ndarray, w: np.ndarray | None = None, ridge: float = 1e-6,
              max_iter: int = 100) -> np.ndarray:
    """Weighted logistic regression by Newton-Raphson with a tiny ridge for stability. Returns coefficients."""
    n, p = x.shape
    w = np.ones(n) if w is None else np.asarray(w, float)
    beta = np.zeros(p)
    for _ in range(max_iter):
        eta = np.clip(x @ beta, -30, 30)
        mu = 1.0 / (1.0 + np.exp(-eta))
        grad = x.T @ (w * (y - mu)) - ridge * beta
        h = (x * (w * mu * (1 - mu))[:, None]).T @ x + ridge * np.eye(p)
        step = np.linalg.solve(h, grad)
        beta += step
        if np.max(np.abs(step)) < 1e-8:
            break
    return beta


def propensity_scores(df: pd.DataFrame, exposure: str, covariates: list[str],
                      weights: np.ndarray | None = None) -> np.ndarray:
    """P(exposure = 1 | covariates) from a main-effects logistic model (continuous covariates standardised)."""
    y = df[exposure].to_numpy(float)
    if not set(np.unique(y)) <= {0.0, 1.0}:
        raise ValueError(f"exposure {exposure!r} must be coded 0/1")
    if y.min() == y.max():
        raise ValueError(f"exposure {exposure!r} has only one level")
    x = design_matrix(df, covariates)
    xs = (x - x.mean()) / x.std(ddof=0).replace(0, 1.0)
    xm = np.column_stack([np.ones(len(xs)), xs.to_numpy(float)])
    beta = _logistic(xm, y, weights)
    return 1.0 / (1.0 + np.exp(-np.clip(xm @ beta, -30, 30)))


def stabilized_weights(exposure: np.ndarray, ps: np.ndarray, truncate: tuple[float, float] | None = (0.01, 0.99),
                       base_weights: np.ndarray | None = None) -> np.ndarray:
    """Stabilised ATE weights P(A=a)/P(A=a|L), optionally truncated at percentiles of the weight distribution."""
    a = np.asarray(exposure, float)
    ps = np.clip(np.asarray(ps, float), 1e-6, 1 - 1e-6)
    bw = np.ones_like(a) if base_weights is None else np.asarray(base_weights, float)
    p1 = np.sum(bw * a) / np.sum(bw)
    w = np.where(a == 1, p1 / ps, (1 - p1) / (1 - ps))
    if truncate is not None:
        lo, hi = np.quantile(w, truncate)
        w = np.clip(w, lo, hi)
    return w


def _wmean_var(x: np.ndarray, w: np.ndarray) -> tuple[float, float]:
    m = np.sum(w * x) / np.sum(w)
    v = np.sum(w * (x - m) ** 2) / np.sum(w)
    return m, v


def balance_table(df: pd.DataFrame, exposure: str, covariates: list[str], weights: np.ndarray | None = None) -> pd.DataFrame:
    """Standardised mean differences (pooled unweighted SD in the denominator) before/with weights."""
    x = design_matrix(df, covariates)
    a = df[exposure].to_numpy(float)
    w = np.ones(len(a)) if weights is None else np.asarray(weights, float)
    rows = []
    for c in x.columns:
        v = x[c].to_numpy(float)
        m1u, v1u = _wmean_var(v[a == 1], np.ones(int((a == 1).sum())))
        m0u, v0u = _wmean_var(v[a == 0], np.ones(int((a == 0).sum())))
        sd = np.sqrt((v1u + v0u) / 2) or 1.0
        m1, _ = _wmean_var(v[a == 1], w[a == 1])
        m0, _ = _wmean_var(v[a == 0], w[a == 0])
        rows.append({"covariate": c, "smd_unweighted": (m1u - m0u) / sd, "smd_weighted": (m1 - m0) / sd})
    return pd.DataFrame(rows)
