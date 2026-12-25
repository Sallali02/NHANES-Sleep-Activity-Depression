/* 01b_qc_checks.sql
   Quality-control queries to run AFTER 01_build_and_clean.sql.
   Each query answers one "did the cleaning do what we expected?" question. */

-- QC 1: participant funnel. How many people are lost at each step?
-- (SUM() OVER () is a window function: it totals the whole column so we can show each step as a share.)
SELECT step, n, ROUND(100.0 * n / MAX(n) OVER (), 1) AS pct_of_examined
FROM (
  SELECT '1 examined participants' AS step, COUNT(*) AS n FROM analysis_clean
  UNION ALL SELECT '2 age 20+', COUNT(*) FROM analysis_clean WHERE age >= 20
  UNION ALL SELECT '3 ...with valid PHQ-9', COUNT(*) FROM analysis_clean WHERE age >= 20 AND phq9_total IS NOT NULL
  UNION ALL SELECT '4 ...with valid sleep', COUNT(*) FROM analysis_clean WHERE age >= 20 AND phq9_total IS NOT NULL AND sleep_hrs_avg IS NOT NULL
  UNION ALL SELECT '5 ...with valid activity', COUNT(*) FROM analysis_clean WHERE age >= 20 AND phq9_total IS NOT NULL AND sleep_hrs_avg IS NOT NULL AND mvpa_min_week IS NOT NULL
  UNION ALL SELECT '6 ...with education (final analysis sample)', COUNT(*) FROM analysis_clean WHERE in_analysis = 1
);

-- QC 2: no duplicate participants (should return 0 rows)
SELECT SEQN, COUNT(*) AS n FROM analysis_clean GROUP BY SEQN HAVING COUNT(*) > 1;

-- QC 3: any impossible values left in the analysis sample? (every count should be 0)
SELECT
  SUM(phq9_total NOT BETWEEN 0 AND 27)         AS bad_phq,
  SUM(sleep_hrs_avg NOT BETWEEN 2 AND 14)      AS bad_sleep,
  SUM(mvpa_min_week < 0)                       AS neg_activity,
  SUM(mvpa_min_week_wins > (SELECT mvpa_cap_p99 FROM caps)) AS above_cap
FROM analysis_clean WHERE in_analysis = 1;

-- QC 4: the activity cap and how many people it touched
SELECT (SELECT mvpa_cap_p99 FROM caps) AS cap_minutes_per_week,
       SUM(mvpa_min_week > (SELECT mvpa_cap_p99 FROM caps)) AS people_capped,
       MAX(mvpa_min_week) AS largest_value_before_cap
FROM analysis_clean WHERE in_analysis = 1;

-- QC 5: distribution of the main groupings (unweighted counts)
SELECT 'sleep_cat' AS var, sleep_cat AS level, COUNT(*) AS n FROM analysis_clean WHERE in_analysis=1 GROUP BY sleep_cat
UNION ALL SELECT 'mvpa_cat', mvpa_cat, COUNT(*) FROM analysis_clean WHERE in_analysis=1 GROUP BY mvpa_cat
UNION ALL SELECT 'edu_grp', edu_grp, COUNT(*) FROM analysis_clean WHERE in_analysis=1 GROUP BY edu_grp
UNION ALL SELECT 'race_eth', race_eth, COUNT(*) FROM analysis_clean WHERE in_analysis=1 GROUP BY race_eth
ORDER BY var, level;

-- QC 6: survey design intact? Expect 15 strata and 30 PSU-within-stratum cells for this cycle.
SELECT COUNT(DISTINCT strata) AS strata, COUNT(DISTINCT strata || '-' || psu) AS psu_cells FROM analysis_clean;
