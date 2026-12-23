"""All NHANES analyses of oralmort (writes results/*.json and docs/figures/*.png).

Run after scripts/download_nhanes.py:  python experiments/run_nhanes.py [data/raw]
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from oralmort.cox import cox_hr, ipw_cox
from oralmort.evalue import evalue_estimate
from oralmort.nhanes import NEGATIVE_CONTROL_EXPOSURE, PRACTICES, UCOD, add_missing_indicators, build_cohort
from oralmort.power import interaction_power

RAW = next((a for a in sys.argv[1:] if not a.startswith("--")), "data/raw")
OUT = Path("results")
FIG = Path("docs/figures")
OUT.mkdir(exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
SEED = 20261223
EXPOSURES = list(PRACTICES) + list(NEGATIVE_CONTROL_EXPOSURE)

LADDER = {
    "L0_crude": [],
    "L1_age_sex": ["age", "age2", "male"],
    "L2_socioeconomic": ["ethnicity", "education", "pir", "lives_alone", "insured", "cycle"],
    "L3_behaviours": ["smoking", "current_drinker", "bmi", "recreational_activity"],
    "L4_health_paperlike": ["self_rated_health", "depression", "teeth"],
    "L5_comorbidity": ["diabetes", "cvd", "cancer", "copd"],
}


def cumulative(keys):
    cov = []
    for k in LADDER:
        cov += LADDER[k]
        if k == keys:
            return cov
    raise KeyError(keys)


PRIMARY = cumulative("L4_health_paperlike")
def _flag(cond, raw):
    """1/0 moderator with NaN where the underlying variable is missing (dropped per moderator)."""
    return cond.astype(float).where(raw.notna())


MODERATORS = {
    "age_75plus": lambda d: (d.age >= 75).astype(float),
    "male": lambda d: d.male_raw.astype(float),
    "college": lambda d: _flag(d.education_raw == "college", d.education_raw),
    "pir_below_2": lambda d: _flag(d.pir_raw < 2, d.pir_raw),
    "ever_smoker": lambda d: _flag(d.smoking_raw.isin(["former", "current"]), d.smoking_raw),
    "current_drinker": lambda d: _flag(d.current_drinker_raw == 1, d.current_drinker_raw),
    "bmi_30plus": lambda d: _flag(d.bmi_raw >= 30, d.bmi_raw),
    "recreational_activity": lambda d: _flag(d.recreational_activity_raw == 1, d.recreational_activity_raw),
    "lives_alone": lambda d: d.lives_alone_raw.astype(float),
    "fair_poor_health": lambda d: _flag(d.self_rated_health_raw == "fair_poor", d.self_rated_health_raw),
    "teeth_below_20": lambda d: _flag(d.teeth_raw < 20, d.teeth_raw),
    "depression": lambda d: _flag(d.depression_raw == 1, d.depression_raw),
}


def rnd(x, k=4):
    if isinstance(x, dict):
        return {a: rnd(b, k) for a, b in x.items()}
    if isinstance(x, list):
        return [rnd(b, k) for b in x]
    if isinstance(x, float):
        return round(x, k) if math.isfinite(x) else None
    return x


def dump(name, obj):
    (OUT / name).write_text(json.dumps(rnd(obj), indent=2))
    print("wrote", OUT / name)


def prepare(min_age=65):
    d, flow = build_cohort(RAW, min_age=min_age)
    d["age2"] = (d["age"] - 72.0) ** 2 / 10.0
    for c in ["education", "pir", "smoking", "current_drinker", "bmi", "recreational_activity", "lives_alone",
              "self_rated_health", "teeth", "depression", "male"]:
        d[c + "_raw"] = d[c]
    allcov = sorted({c for v in LADDER.values() for c in v})
    d, _ = add_missing_indicators(d, allcov)
    return d, flow


def expand(d, cov):
    """Covariate list including the missing indicators created for continuous covariates."""
    out = []
    for c in cov:
        out.append(c)
        if c + "_missing" in d.columns:
            out.append(c + "_missing")
    return out


def main():
    t0 = time.time()
    d, flow = prepare(65)
    w = d["wt_mec"].to_numpy(float)
    py = d["months"].sum() / 12
    cohort = {
        "flow": flow, "n": len(d), "deaths": int(d.died.sum()), "person_years": py,
        "rate_per_1000py": 1000 * d.died.sum() / py, "median_followup_months": float(d.months.median()),
        "max_followup_months": float(d.months.max()), "deaths_by_cause": {UCOD[int(k)]: int(v) for k, v in d.loc[d.died == 1, "ucod"].value_counts().items()},
        "weighted_mean_age": float(np.average(d.age, weights=w)), "share_age_80_topcoded": float((d.age >= 80).mean()),
        "weighted_male": float(np.average(d.male_raw, weights=w)),
        "prevalence": {}, "missing_counts": {c: int(d[c + "_raw"].isna().sum()) for c in
                                            ["education", "pir", "smoking", "current_drinker", "bmi", "recreational_activity", "depression"]},
        "definitions": {**PRACTICES, **NEGATIVE_CONTROL_EXPOSURE},
    }
    for e in EXPOSURES:
        m = d[e].notna()
        cohort["prevalence"][e] = {"n_answered": int(m.sum()), "n_exposed": int(d.loc[m, e].sum()),
                                   "weighted": float(np.average(d.loc[m, e], weights=w[m]))}
    dump("cohort.json", cohort)

    cov = expand(d, PRIMARY)
    # E2 primary IPW
    main_res = {}
    for e in EXPOSURES:
        s = d[d[e].notna()].reset_index(drop=True)
        r = ipw_cox(s, e, cov, survey_weight="wt_mec", cluster="cluster")
        cum_risk = float(s.died.mean())
        ev = evalue_estimate(r["hr"], r["lower"], r["upper"], rare=cum_risk < 0.15)
        r["evalue"] = ev.to_dict()
        r["cumulative_mortality"] = cum_risk
        # sensitivity: IPW without survey weights; untruncated weights
        r["no_survey_weights"] = ipw_cox(s, e, cov, cluster="cluster")
        r["untruncated"] = ipw_cox(s, e, cov, survey_weight="wt_mec", cluster="cluster", truncate=None)
        r["plus_comorbidity"] = ipw_cox(s, e, expand(d, cumulative("L5_comorbidity")), survey_weight="wt_mec", cluster="cluster")
        r["without_teeth"] = ipw_cox(s, e, [c for c in cov if not c.startswith("teeth")], survey_weight="wt_mec", cluster="cluster")
        main_res[e] = r
        print(e, round(r["hr"], 3), round(r["lower"], 3), round(r["upper"], 3), "smd", round(r["max_abs_smd_after"], 3))
    dump("ipw_main.json", {"covariates": cov, "results": main_res,
                           "note": "Stabilised ATE weights (1st/99th percentile truncation) x NHANES MEC weight; robust variance clustered on stratum-PSU"})

    # complete-case sensitivity
    cc = {}
    raw_cols = [c + "_raw" for c in ["education", "pir", "smoking", "current_drinker", "bmi", "recreational_activity", "depression"]]
    for e in EXPOSURES:
        s = d[d[e].notna() & d[raw_cols].notna().all(axis=1)].reset_index(drop=True)
        cc[e] = ipw_cox(s, e, [c for c in cov if not c.endswith("_missing")], survey_weight="wt_mec", cluster="cluster")
    dump("complete_case.json", cc)

    # E3 adjustment ladder (survey-weighted covariate-adjusted Cox)
    ladder = {}
    for e in EXPOSURES:
        s = d[d[e].notna()].reset_index(drop=True)
        ladder[e] = {}
        for k in LADDER:
            c = expand(d, cumulative(k))
            ladder[e][k] = cox_hr(s, e, covariates=c or None, weights=s.wt_mec.to_numpy(float), cluster="cluster")
    dump("ladder.json", {"levels": LADDER, "results": ladder})

    # E4 cause-specific (other deaths censored)
    groups = {"cardiovascular": [1, 5], "cancer": [2], "respiratory_incl_pneumonia": [3, 8], "unintentional_injury": [4],
              "other_causes": [6, 7, 9, 10]}
    cause = {}
    for e in EXPOSURES:
        s = d[d[e].notna()].reset_index(drop=True)
        cause[e] = {}
        for g, codes in groups.items():
            s = s.copy()
            s["ev"] = ((s.died == 1) & s.ucod.isin(codes)).astype(float)
            r = ipw_cox(s, e, cov, event="ev", survey_weight="wt_mec", cluster="cluster")
            cause[e][g] = r
    dump("cause_specific.json", {"groups": groups, "results": cause,
                                 "note": "Cause-specific hazards; few events for injury and respiratory deaths, read with caution"})

    # E5 negative-control calibration: HR_practice / HR_oral_cancer_exam on the same participants, with a stratified
    # PSU bootstrap (PSUs resampled with replacement within strata, as in the survey design)
    rng = np.random.default_rng(SEED)
    base = d[d["oral_cancer_exam"].notna()].reset_index(drop=True)
    B = 200

    def log_ratio(frame, e):
        s = frame[frame[e].notna()].reset_index(drop=True)
        return math.log(ipw_cox(s, e, cov, survey_weight="wt_mec")["hr"]) - math.log(
            ipw_cox(s, "oral_cancer_exam", cov, survey_weight="wt_mec")["hr"])

    point = {e: log_ratio(base, e) for e in PRACTICES}
    boots = {e: [] for e in PRACTICES}
    groups_psu = {k: g.index.to_numpy() for k, g in base.groupby("cluster")}
    strata = {}
    for k in groups_psu:
        strata.setdefault(k.split("_")[0], []).append(k)
    for _b in range(B):
        idx = []
        for psus in strata.values():
            for k in rng.choice(psus, size=len(psus), replace=True):
                idx.append(groups_psu[k])
        bs = base.iloc[np.concatenate(idx)].reset_index(drop=True)
        for e in PRACTICES:
            try:
                boots[e].append(log_ratio(bs, e))
            except Exception:  # noqa: BLE001
                pass
    calib = {}
    for e in PRACTICES:
        arr = np.array(boots[e])
        calib[e] = {"ratio": math.exp(point[e]), "lower": float(np.exp(np.percentile(arr, 2.5))),
                    "upper": float(np.exp(np.percentile(arr, 97.5))), "boot_reps": int(len(arr))}
    # how strongly the negative control is tied to the practices (phi), and its HR additionally adjusted for a past-year visit
    phi = {}
    for e in PRACTICES:
        s = base[base[e].notna()]
        phi[e] = {"phi": float(np.corrcoef(s[e], s["oral_cancer_exam"])[0, 1]),
                  "exam_prevalence_if_exposed": float(s.loc[s[e] == 1, "oral_cancer_exam"].mean()),
                  "exam_prevalence_if_unexposed": float(s.loc[s[e] == 0, "oral_cancer_exam"].mean())}
    nc_adj = ipw_cox(base, "oral_cancer_exam", cov + ["visit_12m"], survey_weight="wt_mec", cluster="cluster")
    dump("negative_control_calibration.json", {"method": "ratio of IPW HRs (practice / oral cancer exam), same participants and "
                                               "covariates; stratified PSU bootstrap (percentile CI); assumes similar confounding for both "
                                               "exposures (heuristic, not a formal correction). The negative control is correlated with the "
                                               "practices (phi), so ratios for visit exposures are not informative.",
                                               "B": B, "seed": SEED, "results": calib, "phi": phi,
                                               "negative_control_hr_adjusted_for_visit_12m": nc_adj})

    # E6 effect modification (IPW weights, exposure x moderator), Holm across moderators per exposure
    em = {}
    for e in ["visit_12m", "preventive_visit_12m", "interdental_any", "mouthwash_any"]:
        s = d[d[e].notna()].reset_index(drop=True)
        from oralmort.ipw import propensity_scores, stabilized_weights
        bw = s.wt_mec.to_numpy(float)
        ps = propensity_scores(s, e, cov, weights=bw)
        sw = stabilized_weights(s[e].to_numpy(float), ps, base_weights=bw) * bw / bw.mean()
        rows = {}
        for mname, f in MODERATORS.items():
            mm = f(s).to_numpy(float)
            keep = ~np.isnan(mm)
            m = mm[keep]
            if m.min() == m.max():
                continue
            a_ = s[e].to_numpy(float)[keep]
            fr = pd.DataFrame({"a": a_, "m": m, "am": a_ * m,
                               "months": s.months.to_numpy(float)[keep], "died": s.died.to_numpy(float)[keep],
                               "cl": s.cluster.to_numpy()[keep]})
            from lifelines import CoxPHFitter
            cph = CoxPHFitter()
            fr["_w"] = sw[keep]
            cph.fit(fr, "months", "died", weights_col="_w", cluster_col="cl", robust=True)
            b = cph.params_
            se = cph.standard_errors_
            hr0 = math.exp(b["a"])
            hr1 = math.exp(b["a"] + b["am"])
            rows[mname] = {"hr_moderator_0": hr0, "hr_moderator_1": hr1, "ratio": math.exp(b["am"]),
                           "ratio_lower": math.exp(b["am"] - 1.96 * se["am"]), "ratio_upper": math.exp(b["am"] + 1.96 * se["am"]),
                           "p": float(cph.summary.loc["am", "p"]), "n_moderator_1": int(m.sum()), "n_used": int(keep.sum())}
        ps_sorted = sorted(rows.items(), key=lambda kv: kv[1]["p"])
        k = len(ps_sorted)
        running = 0.0
        for i, (mn, r) in enumerate(ps_sorted):
            running = max(running, min(1.0, (k - i) * r["p"]))
            rows[mn]["p_holm"] = running
        em[e] = rows
    dump("effect_modification.json", {"note": "IPW (primary weights, not re-estimated within moderator levels) Cox with exposure x moderator; "
                                              "participants with a missing moderator dropped for that moderator; Holm within exposure; "
                                              "4 of 6 practices tested",
                                      "results": em})

    # E7 power to detect effect modification: JAGES-like design and this NHANES cohort
    risk_jages = 1 - math.exp(-0.0173 * 6.6)
    pw = {"jages_like": {"n": 9676, "cumulative_risk_unexposed_assumed": risk_jages, "grid": []},
          "nhanes_cohort": {"n": len(d), "cumulative_risk_unexposed_assumed": float(d.died.mean()), "grid": []}}
    for key in pw:
        n = pw[key]["n"]
        r0 = pw[key]["cumulative_risk_unexposed_assumed"]
        for pe in (0.2, 0.5):
            for pm in (0.2, 0.5):
                for ratio in (0.7, 0.8, 1.25):
                    res = interaction_power(n, pe, pm, r0, 0.8, ratio)
                    pw[key]["grid"].append({"p_exposed": pe, "p_moderator": pm, "hr_reference": 0.8, "ratio_of_hrs": ratio,
                                            "power": res["power"], "detectable_ratio_80": res["detectable_ratio_80"]})
    # 12 moderators tested at alpha 0.05 each
    dump("interaction_power.json", {"note": "Wald test of log ratio of HRs; var ~ sum of 1/expected events in the 4 cells; "
                                            "JAGES-like risk from 17.3 deaths/1000 PY over 6.6 years (paper)", "results": pw})

    # E8 E-values for the paper's published HRs
    paper = {"tongue_cleaner": (0.77, 0.68, 0.87), "interdental_cleaner": (0.89, 0.80, 0.99)}
    pev = {}
    for k, (h, lo, hi) in paper.items():
        pev[k] = {"rare_outcome": evalue_estimate(h, lo, hi, rare=True).to_dict(),
                  "common_outcome": evalue_estimate(h, lo, hi, rare=False).to_dict()}
    dump("paper_evalues.json", {"source": "Wang et al. J Dent 2026;172:106789 (JAGES), published HRs; 6-year cumulative "
                                          "mortality about 11% (rare-outcome approximation is the appropriate one)", "results": pev})

    # E9 floss-days dose response and age 60+ sensitivity
    s = d[d.interdental_daily.notna()].reset_index(drop=True).copy()
    s["floss_1_6"] = ((s.interdental_any == 1) & (s.interdental_daily == 0)).astype(float)
    dose = {"1_6_days_vs_0": cox_hr(s, "floss_1_6", covariates=cov + ["interdental_daily"], weights=s.wt_mec.to_numpy(float), cluster="cluster"),
            "7_days_vs_0": cox_hr(s, "interdental_daily", covariates=cov + ["floss_1_6"], weights=s.wt_mec.to_numpy(float), cluster="cluster")}
    d60, flow60 = prepare(60)
    cov60 = expand(d60, PRIMARY)
    age60 = {"n": len(d60), "deaths": int(d60.died.sum()), "results": {}}
    for e in EXPOSURES:
        s6 = d60[d60[e].notna()].reset_index(drop=True)
        age60["results"][e] = ipw_cox(s6, e, cov60, survey_weight="wt_mec", cluster="cluster")
    interview = {}
    for e in EXPOSURES:
        s7 = d[d[e].notna()].reset_index(drop=True)
        interview[e] = ipw_cox(s7, e, cov, duration="months_interview", survey_weight="wt_mec", cluster="cluster")
    dump("sensitivity.json", {"floss_dose_adjusted_cox": dose, "age_60_plus": age60, "followup_from_interview": interview})

    figures(main_res, ladder, cause)
    print(f"done in {time.time() - t0:.0f} s")


def figures(main_res, ladder, cause):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = {"visit_12m": "Dental visit, 12 m", "preventive_visit_12m": "Preventive visit, 12 m",
              "treatment_visit_12m": "Treatment visit, 12 m", "interdental_any": "Interdental cleaning >=1 d/wk",
              "interdental_daily": "Interdental cleaning daily", "mouthwash_any": "Mouthwash (dental problem)",
              "oral_cancer_exam": "Oral cancer exam (negative control)"}
    fig, ax = plt.subplots(figsize=(7, 4))
    for i, e in enumerate(EXPOSURES):
        r = main_res[e]
        ax.errorbar(r["hr"], i, xerr=[[r["hr"] - r["lower"]], [r["upper"] - r["hr"]]], fmt="o",
                    color="#b03a2e" if e == "oral_cancer_exam" else "#1f4e79", capsize=3)
    ax.axvline(1, color="grey", lw=0.8)
    ax.set_yticks(range(len(EXPOSURES)), [labels[e] for e in EXPOSURES])
    ax.invert_yaxis()
    ax.set_xscale("log")
    ticks = [0.5, 0.75, 1.0, 1.25, 1.5]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("IPW hazard ratio for all-cause death (95% CI)")
    ax.set_title("NHANES 2011-2014, dentate 65+, deaths to 2019", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "ipw_forest.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4))
    ks = list(LADDER)
    for e in ["visit_12m", "preventive_visit_12m", "interdental_any", "mouthwash_any", "oral_cancer_exam"]:
        ax.plot(range(len(ks)), [ladder[e][k]["hr"] for k in ks], marker="o", label=labels[e],
                ls="--" if e == "oral_cancer_exam" else "-")
    ax.axhline(1, color="grey", lw=0.8)
    ax.set_xticks(range(len(ks)), ["crude", "+age/sex", "+SES", "+behaviours", "+health/teeth", "+comorbidity"], rotation=20)
    ax.set_ylabel("Hazard ratio (survey-weighted Cox)")
    ax.set_title("Adjustment ladder")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "adjustment_ladder.png", dpi=150)
    plt.close(fig)


def figures_from_results():
    """Redraw the figures from results/*.json without re-running the models."""
    m = json.loads((OUT / "ipw_main.json").read_text())["results"]
    lad = json.loads((OUT / "ladder.json").read_text())["results"]
    cs = json.loads((OUT / "cause_specific.json").read_text())["results"]
    figures(m, lad, cs)


if __name__ == "__main__":
    if "--figures-only" in sys.argv:
        figures_from_results()
    else:
        main()
