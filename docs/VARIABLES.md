# NHANES variable definitions used by oralmort (2011-2012 G and 2013-2014 H cycles)

| Derived variable | NHANES source | Definition |
|---|---|---|
| visit_12m | OHQ030 | 1 = within 6 months or 6-12 months (codes 1-2); 0 = codes 3-7; 77/99 missing |
| preventive_visit_12m | OHQ030, OHQ033 | visit_12m and main reason "went in on own for check-up/exam/cleaning" or "called in by dentist for check-up" (OHQ033 1-2) |
| treatment_visit_12m | OHQ030, OHQ033 | visit_12m and main reason "something wrong/bothering/hurting" or "treatment of a condition found at an earlier check-up" (OHQ033 3-4) |
| interdental_any / interdental_daily | OHQ870 | days in the past 7 days used dental floss or another device to clean between teeth: >= 1 / = 7 |
| mouthwash_any | OHQ875 | days in the past 7 days used mouthwash or another dental rinse product for a dental problem: >= 1 |
| oral_cancer_exam (negative-control exposure) | OHQ880, OHQ885 | ever had an oral cancer exam in which the doctor pulls the tongue, or feels the neck |
| age, male, ethnicity | RIDAGEYR (top-coded 80), RIAGENDR, RIDRETH3 | |
| education | DMDEDUC2 | < high school / high school / some college / college graduate |
| pir | INDFMPIR | family income-to-poverty ratio (top-coded 5) |
| lives_alone | DMDHHSIZ = 1 | |
| insured | HIQ011 | |
| smoking | SMQ020, SMQ040 | never (< 100 cigarettes) / former / current |
| current_drinker | ALQ101, ALQ110, ALQ120Q | ALQ120Q >= 1 (any drinking in the past 12 months) among those asked it (ALQ101 = 1 or ALQ110 = 1); ALQ120Q = 0, or ALQ101 = 2 and ALQ110 = 2, = non-drinker |
| bmi | BMXBMI | |
| recreational_activity | PAQ650, PAQ665 | any vigorous or moderate recreational activity |
| self_rated_health | HUQ010 | excellent/very good, good, fair/poor |
| depression | DPQ010-DPQ090 | PHQ-9 >= 10 (all 9 items answered) |
| teeth | OHX01TC-OHX32TC | permanent teeth present (code 2) on a complete dentition exam (OHDDESTS = 1) |
| diabetes, cvd, cancer, copd | DIQ010; MCQ160B-F; MCQ220; MCQ160G/K | self-reported diagnosis (sensitivity set only) |
| died, months, ucod | NCHS linked mortality 2019: MORTSTAT, PERMTH_EXM, UCOD_LEADING | follow-up from the MEC examination to death or 31 Dec 2019 (PERMTH_INT in a sensitivity analysis) |
| wt_mec, cluster | WTMEC2YR / 2, SDMVSTRA + SDMVPSU | |

Cause groups (UCOD_LEADING): cardiovascular 001 + 005; cancer 002; respiratory 003 + 008 (chronic lower respiratory,
influenza and pneumonia); unintentional injury 004; other 006, 007, 009, 010.
