# oralmort

[![tests](https://github.com/Decadentry/oralmort/actions/workflows/tests.yml/badge.svg)](https://github.com/Decadentry/oralmort/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25615061.svg)](https://doi.org/10.5281/zenodo.25615061)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10-3.12](https://img.shields.io/badge/python-3.10--3.12-blue.svg)](pyproject.toml)

**Oral-health practices and mortality: inverse-probability-weighted Cox models with negative controls, E-values and
effect-modification power, plus an open NHANES 2011-2014 linked-mortality analysis.**

> Research and education use only. Not a medical device, and not advice on oral hygiene or dental care.

`oralmort` is motivated by Wang, Matsuyama, Kiuchi, Kusama, Ho and Aida,
*Routine oral health practices and all-cause mortality among older Japanese adults: a 6-year cohort study*,
J Dent 2026;172:106789, [doi:10.1016/j.jdent.2026.106789](https://doi.org/10.1016/j.jdent.2026.106789) (JAGES).
That study reported lower mortality with interdental cleaner use (HR 0.89, 95% CI 0.80-0.99) and tongue cleaner use
(HR 0.77, 0.68-0.87). The JAGES data are not public, so this repository does **not** re-analyse them. It provides
(1) a small library for this kind of analysis and (2) an independent analysis of the same question on public US data,
with extra checks for healthy-user confounding. It is independent code; the authors did not publish code and have not
reviewed or endorsed this tool.

## Install and quick start

```bash
pip install git+https://github.com/Decadentry/oralmort
oralmort evalue --hr 0.77 --lower 0.68 --upper 0.87          # E-value 1.92, CI limit 1.56 (rare outcome)
oralmort bias --hr 0.77 --rr-ud 2 --rr-eu 2                  # estimate after a confounder of strength 2 x 2
oralmort power --n 9676 --p-exposed 0.5 --p-moderator 0.5 --risk 0.108 --hr 0.8 --ratio 0.8
```

Reproduce the NHANES analysis (about 3-4 minutes on 2 CPU cores after the download):

```bash
git clone https://github.com/Decadentry/oralmort && cd oralmort
pip install -e ".[dev,experiments]"
python scripts/download_nhanes.py          # NHANES 2011-2014 + NCHS linked mortality 2019 (public domain), into data/raw/
python experiments/run_nhanes.py           # results/*.json, docs/figures/*.png
python experiments/make_tables.py          # docs/results_tables.md
python -m pytest -q
```

Library:

```python
from oralmort import evalue_estimate, interaction_power
from oralmort.cox import ipw_cox            # stabilised IPW x survey weight, weighted Cox, cluster-robust SE, balance
evalue_estimate(0.89, 0.80, 0.99).evalue_ci  # 1.11
```

## What it does

| Module | Content |
|---|---|
| `oralmort.evalue` | E-values for HRs (rare outcome, or common outcome via the square-root HR-to-RR conversion) and RRs; bounding factor; bias-adjusted estimates |
| `oralmort.ipw` | logistic propensity scores, stabilised ATE weights with optional truncation, standardised mean differences |
| `oralmort.cox` | weighted Cox models (lifelines) with robust variance clustered on survey PSUs; `ipw_cox` returns HR, CI, balance and weight diagnostics |
| `oralmort.power` | analytic power and detectable ratio of HRs for effect modification by a binary moderator (checked against simulation in the tests) |
| `oralmort.nhanes` | builds the NHANES 2011-2014 older-adult cohort with oral-health practices and linked mortality (definitions in [docs/VARIABLES.md](docs/VARIABLES.md)) |

## NHANES analysis (method)

Pre-specified in [docs/SPEC.md](docs/SPEC.md). Dentate adults aged 65+ (age top-coded at 80) examined in NHANES 2011-2014,
followed from the examination for death to 31 Dec 2019 (NCHS public-use linked mortality files). Practices asked of adults: past-year dental visit
and its main reason (check-up vs problem/treatment), interdental cleaning days in the past week, mouthwash use for a dental
problem. **Tongue cleaning and toothbrushing frequency are not asked of adults in these cycles**, so the paper's strongest
finding cannot be examined here. Primary analysis: exposure-specific stabilised ATE weights (logistic propensity model with
age, age squared, sex, race/ethnicity, education, income-to-poverty ratio, living alone, insurance, cycle, smoking, current
drinking, BMI, recreational activity, self-rated health, depression and number of teeth; 1st/99th percentile truncation)
multiplied by the MEC weight, weighted Cox model with robust variance clustered on stratum-PSU.
Checks the paper did not report: an adjustment ladder; a **negative-control exposure** (ever had an oral cancer examination:
a marker of contact with dental care with no plausible effect on all-cause death over 6-8 years) and the ratio of each
practice's HR to it; cause-specific hazards; E-values; power to detect effect modification in a JAGES-sized cohort;
sensitivity analyses (complete case, untruncated weights, no survey weights, without teeth, plus comorbidities, age 60+,
interdental-cleaning days).

## Results (all numbers from [docs/results_tables.md](docs/results_tables.md), generated from `results/*.json`)

Cohort: 1,762 dentate adults 65+, 449 deaths, 41.7 deaths per 1,000 person-years, median follow-up 76 months
(cumulative mortality about 25%, so E-values for NHANES use the common-outcome HR-to-RR conversion).

| Exposure (weighted prevalence) | Crude HR | IPW HR (95% CI) | E-value (point, common outcome) |
|---|---|---|---|
| Dental visit in the past 12 months (75.9%) | 0.66 (0.50-0.87) | 0.84 (0.57-1.23) | 1.51 |
| Preventive (check-up) visit, 12 months (55.9%) | 0.71 (0.56-0.89) | 0.95 (0.73-1.25) | 1.22 |
| Problem/treatment visit, 12 months (18.9%) | 0.93 (0.66-1.30) | 0.98 (0.67-1.45) | 1.12 |
| Interdental cleaning >= 1 day/week (73.4%) | 0.57 (0.45-0.73) | 0.88 (0.63-1.22) | 1.42 |
| Interdental cleaning 7 days/week (43.3%) | 0.65 (0.47-0.89) | 0.77 (0.55-1.07) | 1.69 |
| Mouthwash for a dental problem (52.6%) | 1.04 (0.83-1.30) | 0.95 (0.76-1.19) | 1.24 |
| *Negative control:* oral cancer exam ever (48.0%) | 0.65 (0.51-0.83) | 0.91 (0.72-1.15) | 1.34 |

After weighting, the largest standardised mean difference was 0.11 for a past-year visit and 0.05 or less for the others.

Main points:

1. **Crude associations are strongly protective and shrink with adjustment.** Interdental cleaning goes from 0.57 (crude) to
   0.86 with a covariate set approximating the paper's; a past-year dental visit from 0.66 to 0.92 (survey-weighted Cox
   ladder, Table 2).
2. **The negative-control exposure shows the same crude pattern.** Having ever had an oral cancer examination has a crude
   HR of 0.65, so confounding by health-care contact and health-conscious behaviour can produce crude HRs of this size.
   After weighting it is 0.91 (0.72-1.15), which is compatible with no remaining confounding. Ratios of practice HRs to the
   negative-control HR are 0.86-1.11 with wide CIs (Table 5); they neither show nor exclude effects of the practices. The
   negative control is correlated with the practices (oral cancer exams happen mostly at dental visits: phi 0.28 with a
   past-year visit), so the ratios for the visit exposures are not informative.
3. **The lowest point estimate was for daily interdental cleaning** (0.77, 0.55-1.07; 1-6 days per week 0.98), in the same
   direction as the JAGES interdental-cleaner estimate; the CI includes 1. In the age 60+ sensitivity cohort, which contains
   the primary cohort and is one of many sensitivity estimates, it was 0.70 (0.51-0.96).
4. **E-values for the published JAGES HRs are modest** (rare-outcome approach, 6-year mortality about 11%): tongue cleaner
   1.92 (CI limit 1.56), interdental cleaner 1.50 (CI limit 1.11). An unmeasured confounder associated with both practice and
   death by a risk ratio of about 1.5 could explain the interdental estimate, and about 1.1 could move its CI to include 1.
   The JAGES HRs come from IPW models with their own covariate set.
5. **A null effect-modification result is likely for moderate modification.** In a JAGES-sized cohort (n 9,676, cumulative
   mortality about 10.8% from 17.3 deaths/1,000 PY over 6.6 years, HR 0.8 in the reference level), power to detect a ratio of
   HRs of 0.8 is 0.17-0.38 across the splits we assumed; a ratio of 0.7 has power 0.32-0.73; 80% power needs a ratio of about
   0.51-0.68 (Table 7). This is a large-sample approximation that ignores the design effect of weighting (so it is
   optimistic), and the JAGES exposure prevalences are not given in the abstract. In NHANES no moderator passed Holm
   correction (12 moderators, tested for 4 of the 6 practices).
6. Cause-specific estimates are imprecise (35 respiratory deaths; 13 injury deaths, not shown). The negative control's
   respiratory HR (0.41, 0.17-0.96) is from 35 deaths and is best read as imprecise or chance.

## How this compares with the paper

- **Different population and measures.** NHANES is a US national sample including adults with disability or poor health
  (mortality 41.7 vs 17.3 per 1,000 person-years in JAGES, which excluded people certified for long-term care and people not
  functionally independent). The practice questions differ: US interdental "floss or other device" days per week; mouthwash
  only "for a dental problem"; no tongue cleaning, toothpaste or brushing frequency for adults.
- **In line with JAGES where comparable.** JAGES found no significant association for dental visits (treatment or check-up)
  or mouthwash, and neither did this analysis; interdental cleaning points the same way here (daily use) with wider CIs.
  These results neither confirm nor contradict the JAGES estimates.
- **What the extra checks add:** the adjustment ladder and negative-control exposure show how large crude protective
  associations from healthy-user confounding can be in this setting; E-values quantify how robust the published estimates
  are; the power calculation qualifies the "no effect modification" conclusion.

## Limitations

Observational data; self-reported practices at one time point; NHANES age top-coded at 80. 173 examined participants
without a complete dentition examination were excluded. Covariates partly missing (missing-indicator method; complete-case
sensitivity similar; levels with fewer than 10 participants, such as 3 with missing insurance, were merged into the most
frequent level). The preventive-visit reference group mixes non-visitors, problem visits and "other" reasons. Number of teeth
may be a mediator as well as a confounder (a without-teeth sensitivity analysis is reported). The negative control shares
much of the visit exposure; the negative-control ratio is a heuristic that assumes similar confounding for both exposures,
not a formal correction; its bootstrap resamples PSUs within strata. Effect-modification models reuse the overall weights.
Proportional hazards was not formally tested in the weighted models. Follow-up starts at the MEC examination (starting at
the household interview gives the same HRs to two decimals).

## Intended use

Teaching and research on bias analysis in oral-health epidemiology. Not for clinical or individual decisions.

## Data

NHANES 2011-2014 and the NCHS Public-Use Linked Mortality Files (follow-up to 31 Dec 2019), National Center for Health
Statistics, CDC. US government works in the public domain; downloaded by `scripts/download_nhanes.py`, never redistributed
here. Users must follow the NCHS data-use restrictions (no attempt to identify participants).

## How to cite

Software: [doi:10.5281/zenodo.25615061](https://doi.org/10.5281/zenodo.25615061) (v1.0.0; all versions [doi:10.5281/zenodo.25615060](https://doi.org/10.5281/zenodo.25615060)). Technical note (4 pages, PDF in `docs/`): [doi:10.5281/zenodo.25615097](https://doi.org/10.5281/zenodo.25615097).

See [CITATION.cff](CITATION.cff). Please also cite the source paper (Wang et al., J Dent 2026,
doi:10.1016/j.jdent.2026.106789) and NCHS for the data.

## Acknowledgement

The design follows the JAGES analysis of Wang K, Matsuyama Y, Kiuchi S, Kusama T, Ho DSM and Aida J (2026). E-values follow
VanderWeele and Ding (2017). MIT licence, copyright Hossein Boustani Hezarani / Decadentry.
