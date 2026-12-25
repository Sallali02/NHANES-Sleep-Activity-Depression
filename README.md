# Sleep, Physical Activity, and Depressive Symptoms in US Adults

**A survey-weighted analysis of NHANES 2017-2018**

Author: Sara Allali ([LinkedIn](https://www.linkedin.com/in/allalisara) | [Portfolio](https://sallali02.github.io/Portfolio/))

**Tools:** SQL (SQLite), Python (pandas, statsmodels, SciPy, matplotlib) | **Methods:** complex survey design, weighted logistic regression, robustness checks

---

## Question

Are very short or very long sleep, and low leisure-time physical activity, associated with depressive symptoms among US adults?

## Summary of findings

About **8.4%** of US adults aged 20 and older (95% CI 7.2% to 9.6%) had a PHQ-9 depression screening score of 10 or more, the standard cut-off for moderate or worse symptoms. The analysis covers 4,732 adults who represent about 221 million people.

- **Sleep shows a U-shaped pattern.** Adults sleeping under 6 hours a night had about **3 times the odds** of depressive symptoms (adjusted OR 2.96, 95% CI 2.12 to 4.14) compared with adults sleeping 7 to under 9 hours. Adults sleeping 9 or more hours also had higher odds (OR 1.47, CI 1.05 to 2.07).
- **No leisure-time activity was linked to higher odds** (OR 1.79, CI 1.04 to 3.10) compared with meeting the 150 minutes per week guideline. This result is weaker and less stable than the sleep result (see robustness checks).
- Women had higher odds than men (OR 1.60), and adults without a high school diploma had higher odds than college graduates (OR 2.85).

![Depression prevalence by hours of sleep](figures/depression_by_sleep_hours.png)

![Adjusted odds ratios](figures/adjusted_odds_ratios.png)

| Group | % with PHQ-9 of 10 or more | 95% CI |
|-------|---------------------------|--------|
| Sleep under 6 h | 17.9% | 13.3 to 22.6 |
| Sleep 6 to under 7 h | 5.8% | 3.0 to 8.7 |
| Sleep 7 to under 9 h (reference) | 7.0% | 5.7 to 8.3 |
| Sleep 9+ h | 11.3% | 8.6 to 14.1 |
| Leisure activity 0 min/week | 11.2% | 9.0 to 13.4 |
| Leisure activity 150 to 299 min/week | 5.5% | 3.2 to 7.8 |

All percentages are survey-weighted. Full tables are in [`results/`](results/).

## Data

NHANES 2017-2018 (National Center for Health Statistics, CDC). Four files are joined by participant ID: demographics and survey weights (`DEMO_J`), the PHQ-9 depression questionnaire (`DPQ_J`), sleep (`SLQ_J`), and physical activity (`PAQ_J`). See [`data/README.md`](data/README.md) for download links.

## Methods (plain language)

1. **Join and clean in SQL** ([`01_build_and_clean.sql`](01_build_and_clean.sql)). Score the PHQ-9 (nine items, 0 to 27, only for people who answered all nine). Turn refused and "don't know" codes into missing values. Average workday and weekend sleep into one number. Convert activity answers (days per week times minutes per day) into weekly minutes, counting vigorous activity double, which follows public health guidelines.
2. **Handle outliers.** Daily activity values above 14 hours were treated as implausible. For the continuous robustness model, weekly activity was capped at the 99th percentile, computed in SQL with a window function (`PERCENT_RANK`). The main model uses activity groups, which are not affected by extreme values.
3. **Account for the survey design.** NHANES over-samples some groups and samples people in clusters, so results use the exam weights and design-based standard errors (Taylor linearization by stratum and sampling unit). People outside the analysis group receive zero weight rather than being deleted, which keeps the standard errors correct for a subpopulation.
4. **Model.** Survey-weighted logistic regression with PHQ-9 of 10 or more as the outcome, adjusted for age group, gender, race/ethnicity, and education. Results are odds ratios. The comparison group is 7 to under 9 hours of sleep and 150 to 299 minutes per week of leisure activity.

## Robustness checks

| Check | What it tests | Result |
|-------|---------------|--------|
| Delete-one-cluster jackknife | Are the standard errors right? | Within 2% of the main method |
| PHQ-9 scored without its sleep question | Is the sleep result built into the questionnaire? | Short sleep stays strong (OR 2.34, CI 1.52 to 3.61). Long sleep weakens (OR 1.33, CI 0.93 to 1.90) |
| Total activity including job activity | Does the activity result depend on how activity is measured? | The no-activity result is not significant (OR 1.12) |
| Activity as a continuous number (capped at the 99th percentile) | Do outliers drive the result? | No linear effect (OR per 150 min 1.00) |

**Conclusion from the checks:** the short-sleep finding is robust. The long-sleep finding is suggestive but weaker. The activity finding is fragile, so it is reported with caution.

## Data quality issue found along the way

The SAS transport files store every true zero as a tiny number (5.4e-79) instead of 0. A first filter for valid PHQ-9 answers (0 to 3) silently dropped everyone who answered "Not at all", leaving 36 people instead of about 5,000. [`00_load_nhanes.py`](00_load_nhanes.py) fixes this, and the quality-control queries in [`01b_qc_checks.sql`](01b_qc_checks.sql) check that nothing impossible remains.

## Limitations

- **Cross-sectional.** One snapshot in time shows association, not cause. Depression can also change sleep and activity.
- **Self-reported** sleep and activity.
- **Complete-case analysis.** About 10% of eligible adults are excluded for missing data.
- **Single cycle.** One two-year survey cycle limits precision for smaller groups, so some intervals are wide.
- **Occupational activity** was excluded from the main measure because it may relate to mood differently from exercise by choice.

## Repository contents

| File | Purpose |
|------|---------|
| `00_load_nhanes.py` | Load raw files into SQLite, fix the zero-encoding problem |
| `01_build_and_clean.sql` | Score, clean, recode, and build the analysis table (commented step by step) |
| `01b_qc_checks.sql` | Quality-control queries |
| `02_weighted_analysis.py` | Survey-weighted statistics, regression, jackknife check, charts |
| `results/` | Output tables (CSV) |
| `figures/` | Charts (PNG) |
| `data/` | Where to place the raw files (see `data/README.md`) |

## How to run

```bash
pip install -r requirements.txt
# download the four .xpt files into data/ (see data/README.md)
python3 00_load_nhanes.py
python3 02_weighted_analysis.py      # also runs 01_build_and_clean.sql
```

`01b_qc_checks.sql` can be run in any SQLite viewer after the analysis script has created `nhanes.db`.
