"""Build an older-adult NHANES 2011-2014 cohort with oral-health practices and NCHS linked mortality (2019).

All inputs are NHANES public-use files and the NCHS public-use Linked Mortality Files (US government works,
public domain). They are downloaded by scripts/download_nhanes.py and never redistributed with this package.
Variable definitions are documented in docs/VARIABLES.md.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

CYCLES = {"G": "2011_2012", "H": "2013_2014"}
FILES = ("DEMO", "OHQ", "OHXDEN", "SMQ", "ALQ", "PAQ", "HUQ", "HIQ", "DIQ", "MCQ", "DPQ", "BMX")
TOOTH_COLS = [f"OHX{i:02d}TC" for i in range(1, 33)]
DPQ_ITEMS = [f"DPQ0{i}0" for i in range(1, 10)]

# NCHS UCOD_LEADING codes
UCOD = {1: "heart", 2: "cancer", 3: "chronic_lower_respiratory", 4: "unintentional_injury", 5: "cerebrovascular",
        6: "alzheimer", 7: "diabetes", 8: "influenza_pneumonia", 9: "kidney", 10: "other"}

PRACTICES = {
    "visit_12m": "Dental visit in the past 12 months (OHQ030 1-2)",
    "preventive_visit_12m": "Past-12-month visit whose main reason was a check-up/cleaning (OHQ030 1-2 and OHQ033 1-2)",
    "treatment_visit_12m": "Past-12-month visit whose main reason was a problem or treatment (OHQ030 1-2 and OHQ033 3-4)",
    "interdental_any": "Dental floss or another interdental device on >= 1 of the past 7 days (OHQ870 >= 1)",
    "interdental_daily": "Dental floss or another interdental device on all 7 days (OHQ870 = 7)",
    "mouthwash_any": "Mouthwash for a dental problem on >= 1 of the past 7 days (OHQ875 >= 1)",
}
NEGATIVE_CONTROL_EXPOSURE = {"oral_cancer_exam": "Ever had an oral cancer examination (OHQ880 = 1 or OHQ885 = 1)"}


def read_mortality(path: str | Path) -> pd.DataFrame:
    """Parse an NCHS public-use linked mortality file (fixed width, NHANES layout)."""
    colspecs = [(0, 14), (14, 15), (15, 16), (16, 19), (42, 45), (45, 48)]
    names = ["SEQN", "eligstat", "mortstat", "ucod_leading", "permth_int", "permth_exm"]
    df = pd.read_fwf(path, colspecs=colspecs, names=names, dtype=str)
    for c in names:
        df[c] = pd.to_numeric(df[c].str.strip(), errors="coerce")
    return df


def _read(raw: Path, name: str, letter: str) -> pd.DataFrame:
    return pd.read_sas(raw / f"{name}_{letter}.xpt", format="xport")


def _clean(s: pd.Series, valid: set[float]) -> pd.Series:
    s = s.round(6)
    return s.where(s.isin(valid))


def load_raw(raw: str | Path) -> pd.DataFrame:
    """Merge the NHANES files and mortality records of 2011-2012 and 2013-2014 (one row per participant)."""
    raw = Path(raw)
    parts = []
    for letter, label in CYCLES.items():
        df = _read(raw, "DEMO", letter)
        for name in FILES[1:]:
            df = df.merge(_read(raw, name, letter), on="SEQN", how="left", suffixes=("", f"_{name}"))
        mort = read_mortality(raw / f"NHANES_{label}_MORT_2019_PUBLIC.dat")
        df = df.merge(mort, on="SEQN", how="left")
        df["cycle"] = label
        parts.append(df)
    return pd.concat(parts, ignore_index=True)


def derive(df: pd.DataFrame) -> pd.DataFrame:
    """Derive exposures, covariates and outcomes. Returns a new frame (all participants, no exclusions)."""
    out = pd.DataFrame({"SEQN": df["SEQN"].astype(int), "cycle": df["cycle"]})
    out["age"] = df["RIDAGEYR"]
    out["male"] = (df["RIAGENDR"] == 1).astype(float)
    eth = df["RIDRETH3"].map({1: "mexican", 2: "other_hispanic", 3: "white", 4: "black", 6: "asian", 7: "other"})
    out["ethnicity"] = pd.Categorical(eth, categories=["white", "mexican", "other_hispanic", "black", "asian", "other"])
    edu = _clean(df["DMDEDUC2"], {1, 2, 3, 4, 5}).map({1: "lt_hs", 2: "lt_hs", 3: "hs", 4: "some_college", 5: "college"})
    out["education"] = edu
    out["pir"] = df["INDFMPIR"]
    out["lives_alone"] = (df["DMDHHSIZ"] == 1).astype(float)
    # smoking: never / former / current
    smk = np.where(df["SMQ020"] == 2, "never",
                   np.where(df["SMQ040"].isin([1, 2]), "current", np.where(df["SMQ040"] == 3, "former", None)))
    out["smoking"] = pd.Series(smk, index=df.index).where(df["SMQ020"].isin([1, 2]))
    # alcohol: current drinker = any drinking in the past 12 months (ALQ120Q >= 1). ALQ120Q is asked when ALQ101 = 1
    # (12+ drinks in the past year) or ALQ110 = 1 (12+ drinks in any one year); ALQ101 = 2 and ALQ110 = 2 -> non-drinker.
    q = _clean(df["ALQ120Q"], set(range(0, 366)))
    asked = (df["ALQ101"] == 1) | (df["ALQ110"] == 1)
    alc = np.where(asked & (q >= 1), 1.0, np.where(asked & (q == 0), 0.0, np.nan))
    alc = np.where((df["ALQ101"] == 2) & (df["ALQ110"] == 2), 0.0, alc)
    out["current_drinker"] = alc
    out["bmi"] = df["BMXBMI"]
    pa = np.where((df["PAQ650"] == 1) | (df["PAQ665"] == 1), 1.0,
                  np.where((df["PAQ650"] == 2) & (df["PAQ665"] == 2), 0.0, np.nan))
    out["recreational_activity"] = pa
    out["self_rated_health"] = _clean(df["HUQ010"], {1, 2, 3, 4, 5}).map(
        {1: "excellent_vgood", 2: "excellent_vgood", 3: "good", 4: "fair_poor", 5: "fair_poor"})
    dpq = df[DPQ_ITEMS].round(6)
    items = dpq.where(dpq.isin([0, 1, 2, 3]))
    phq = items.sum(axis=1, min_count=9)
    out["depression"] = np.where(phq.isna(), np.nan, (phq >= 10).astype(float))
    out["diabetes"] = np.where(df["DIQ010"] == 1, 1.0, np.where(df["DIQ010"].isin([2, 3]), 0.0, np.nan))
    cvd_cols = ["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]
    cvd = df[cvd_cols]
    out["cvd"] = np.where((cvd == 1).any(axis=1), 1.0, np.where((cvd == 2).all(axis=1), 0.0, np.nan))
    out["cancer"] = np.where(df["MCQ220"] == 1, 1.0, np.where(df["MCQ220"] == 2, 0.0, np.nan))
    out["copd"] = np.where((df[["MCQ160G", "MCQ160K"]] == 1).any(axis=1), 1.0,
                           np.where((df[["MCQ160G", "MCQ160K"]] == 2).all(axis=1), 0.0, np.nan))
    out["insured"] = np.where(df["HIQ011"] == 1, 1.0, np.where(df["HIQ011"] == 2, 0.0, np.nan))
    # dentition: permanent teeth present (code 2) among 32 positions; exam must be complete
    tc = df[TOOTH_COLS]
    complete = (df["OHDDESTS"] == 1) & tc.notna().all(axis=1) & ~(tc == 9).any(axis=1)
    out["teeth"] = np.where(complete, (tc == 2).sum(axis=1), np.nan)
    # practices
    visit = _clean(df["OHQ030"], {1, 2, 3, 4, 5, 6, 7})
    reason = _clean(df["OHQ033"], {1, 2, 3, 4, 5})
    v12 = np.where(visit.isna(), np.nan, visit.isin([1, 2]).astype(float))
    out["visit_12m"] = v12
    prev = np.where(visit.isna(), np.nan, (visit.isin([1, 2]) & reason.isin([1, 2])).astype(float))
    prev = np.where(visit.isin([1, 2]) & reason.isna(), np.nan, prev)
    out["preventive_visit_12m"] = prev
    trt = np.where(visit.isna(), np.nan, (visit.isin([1, 2]) & reason.isin([3, 4])).astype(float))
    trt = np.where(visit.isin([1, 2]) & reason.isna(), np.nan, trt)
    out["treatment_visit_12m"] = trt
    floss = _clean(df["OHQ870"], set(range(0, 8)))
    out["interdental_any"] = np.where(floss.isna(), np.nan, (floss >= 1).astype(float))
    out["interdental_daily"] = np.where(floss.isna(), np.nan, (floss == 7).astype(float))
    mw = _clean(df["OHQ875"], set(range(0, 8)))
    out["mouthwash_any"] = np.where(mw.isna(), np.nan, (mw >= 1).astype(float))
    e1, e2 = df["OHQ880"], df["OHQ885"]
    out["oral_cancer_exam"] = np.where((e1 == 1) | (e2 == 1), 1.0, np.where((e1 == 2) & (e2 == 2), 0.0, np.nan))
    # outcomes: follow-up in months from the MEC examination (permth_exm). Dentition comes from the examination, so
    # starting at the examination avoids immortal time between interview and exam; permth_int is kept for sensitivity.
    out["examined"] = (df["RIDSTATR"] == 2).astype(float)
    out["eligible_linkage"] = (df["eligstat"] == 1).astype(float)
    out["died"] = df["mortstat"]
    out["months"] = df["permth_exm"]
    out["months_interview"] = df["permth_int"]
    out["ucod"] = df["ucod_leading"]
    # design
    out["wt_mec"] = df["WTMEC2YR"] / 2.0  # two 2-year cycles combined
    out["strata"] = df["SDMVSTRA"]
    out["psu"] = df["SDMVPSU"]
    out["cluster"] = (df["SDMVSTRA"].astype("Int64").astype(str) + "_" + df["SDMVPSU"].astype("Int64").astype(str))
    return out


def build_cohort(raw: str | Path, min_age: int = 65) -> tuple[pd.DataFrame, list[dict]]:
    """Apply the eligibility steps and return (cohort, flow). Flow lists n after each step."""
    d = derive(load_raw(raw))
    flow = [{"step": "NHANES 2011-2014 participants", "n": len(d)}]

    def step(mask, label):
        nonlocal d
        d = d[mask].copy()
        flow.append({"step": label, "n": len(d)})

    step(d["age"] >= min_age, f"aged {min_age}+ (age top-coded at 80)")
    step(d["examined"] == 1, "interviewed and examined in the MEC (RIDSTATR = 2)")
    step(d["eligible_linkage"] == 1, "eligible for mortality linkage")
    step(d["months"].notna() & (d["months"] > 0), "follow-up time from the examination available and > 0 months")
    step(d["teeth"].notna(), "complete dentition examination")
    step(d["teeth"] >= 1, "dentate (>= 1 permanent tooth)")
    step(d["visit_12m"].notna(), "answered the last-dental-visit question")
    return d.reset_index(drop=True), flow


def _merge_rare(s: pd.Series, min_level: int) -> pd.Series:
    counts = s.value_counts()
    rare = counts[counts < min_level].index
    if len(rare):
        s = s.where(~s.isin(rare), counts.idxmax())
    return s


def add_missing_indicators(df: pd.DataFrame, covariates: list[str], min_level: int = 10) -> tuple[pd.DataFrame, list[str]]:
    """Categorical covariates get a 'missing' level; continuous ones median imputation + an indicator.

    Levels (including 'missing') with fewer than `min_level` participants are merged into the most frequent level,
    so that no sparse dummy makes the Cox model diverge. Returns the frame and the expanded covariate list.
    Used for the primary analysis; complete-case is a sensitivity.
    """
    df = df.copy()
    cov = []
    for c in covariates:
        s = df[c]
        if s.dtype == object or isinstance(s.dtype, pd.CategoricalDtype):
            s = s.astype(object).where(s.notna(), "missing")
            df[c] = _merge_rare(s.astype(str), min_level)
            cov.append(c)
        elif set(pd.unique(s.dropna())) <= {0.0, 1.0}:
            df[c] = _merge_rare(s.map({0.0: "no", 1.0: "yes"}).where(s.notna(), "missing").astype(str), min_level)
            cov.append(c)
        else:
            if s.isna().any():
                df[c + "_missing"] = s.isna().astype(float)
                cov.append(c + "_missing")
            df[c] = s.fillna(s.median())
            cov.append(c)
    return df, cov
