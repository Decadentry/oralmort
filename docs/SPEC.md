# oralmort specification (S1, 23 Dec 2026)

## Problem
Wang, Matsuyama, Kiuchi, Kusama, Ho and Aida (J Dent 2026;172:106789, doi:10.1016/j.jdent.2026.106789) followed 9,676
community-dwelling, dentate, functionally independent Japanese adults aged 65+ (JAGES 2016) for about 6 years and reported
lower all-cause mortality with interdental cleaner use (HR 0.89, 95% CI 0.80-0.99) and tongue cleaner use (HR 0.77, 0.68-0.87)
from inverse-probability-weighted Cox models, with no significant effect modification across 12 moderators.
Routine-practice-mortality associations are vulnerable to healthy-user (healthy-adherer) confounding. The JAGES data are not public.

## What the tool does
1. A small library for this design: stabilised IPW with balance diagnostics, weighted Cox with cluster-robust variance,
   E-values for HRs (rare and common outcomes) and bias-adjusted estimates (bounding factor), and an analytic power
   calculation for effect modification of an HR by a binary moderator. CLI: `oralmort evalue | bias | power | cohort`.
2. An open, independent analysis of the same question on public US data: NHANES 2011-2014 dentate adults 65+ with NCHS
   public-use linked mortality to 31 Dec 2019. Practices available in NHANES: past-year dental visit (and its main reason:
   check-up vs problem/treatment), interdental cleaning days per week, mouthwash use for a dental problem. Tongue cleaning and
   toothbrushing frequency are not asked of adults in these cycles.
3. Edges beyond the paper: adjustment ladder; a negative-control exposure (ever had an oral cancer examination: a marker of
   health-care contact with no plausible effect on all-cause mortality over 6-8 years); cause-specific hazards (with an injury
   negative-control outcome, too few deaths to use); E-values for the paper's and our estimates; negative-control ratio;
   power to detect effect modification in a JAGES-sized cohort; complete-case, untruncated weights, without survey weights,
   without teeth, plus comorbidity, age 60+ and dose (floss days) sensitivity analyses.

## Pre-specified primary analysis
Exposure-specific stabilised ATE weights from a main-effects logistic propensity model (covariates: age, age squared, sex,
race/ethnicity, education, income-to-poverty ratio, living alone, health insurance, survey cycle, smoking, current drinking,
BMI, recreational physical activity, self-rated health, depression (PHQ-9 >= 10), number of permanent teeth), truncated at the
1st/99th percentiles, multiplied by the MEC weight; weighted Cox model with robust variance clustered on stratum-PSU.
Missing covariates: missing-indicator level (categorical) or median + indicator (continuous); levels with < 10 participants are
merged into the modal level. Outcome: all-cause death; time from the household interview (months). Amended at review (23 Dec): time from the MEC
examination (dentition is measured there; avoids immortal time), cohort restricted to RIDSTATR = 2, alcohol coding
corrected (ALQ110 path), moderators with missing values dropped per moderator, stratified PSU bootstrap for the
negative-control ratio; interview-start follow-up kept as a sensitivity analysis.

## Acceptance criteria
- Tests pass on Python 3.10-3.12 (E-value known values, IPW removes simulated confounding, power vs simulation, CLI errors).
- Every number in README/tech note comes from results/*.json via docs/results_tables.md.
- Honest comparison: NHANES is a different population, follow-up and practice set; no claim that the paper is wrong.

Repo: `oralmort`. One line: "Oral-health practices and mortality: IPW Cox models with negative controls, E-values and
effect-modification power, with an open NHANES 2011-2014 linked-mortality analysis". Topics: oral-health, epidemiology,
mortality, inverse-probability-weighting, e-value, negative-control, nhanes, survival-analysis, dental-public-health.
