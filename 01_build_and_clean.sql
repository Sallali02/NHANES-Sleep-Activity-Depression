/* =============================================================================
   01_build_and_clean.sql
   -----------------------------------------------------------------------------
   PROJECT : Sleep, physical activity, and depressive symptoms in US adults
   DATA    : NHANES 2017-2018 (CDC), four files: DEMO_J, DPQ_J, SLQ_J, PAQ_J
   DB      : SQLite (run after 00_load_nhanes.py has created the raw tables)

   RESEARCH QUESTION
     Are short or long sleep and low physical activity associated with
     depressive symptoms (PHQ-9 score of 10 or more) among US adults?

   WHAT THIS FILE DOES (read top to bottom, each step builds on the last)
     STEP 1  Score the PHQ-9 depression questionnaire
     STEP 2  Clean the sleep variables
     STEP 3  Clean the physical activity variables
     STEP 4  Work out an outlier cap for weekly activity (uses a window function)
     STEP 5  Join everything into one analysis-ready table (analysis_clean)

   NAMING: the raw tables are demo, dpq, slq, paq. Every column that starts with
   letters like DPQ, SLQ, PAQ, RIDAGEYR is an original NHANES variable name; the
   readable names (phq9_total, sleep_hrs_avg, ...) are ones we create.

   KEY RULE OF NHANES: "special codes" are stored as numbers. For example 7 or 9
   (or 77/99, 7777/9999) mean "Refused" or "Don't know". They are NOT real
   values, so we must turn them into NULL (missing) before doing any math.
   ========================================================================== */


/* -----------------------------------------------------------------------------
   STEP 1: SCORE THE PHQ-9 (depression screener)
   -----------------------------------------------------------------------------
   The PHQ-9 has nine questions (DPQ010 to DPQ090). Each is answered:
     0 = Not at all, 1 = Several days, 2 = More than half the days,
     3 = Nearly every day, 7 = Refused, 9 = Don't know.
   The total score is the sum of the nine items (range 0 to 27).
   A total of 10 or more is the standard cut-off for "moderate or worse"
   depressive symptoms, which is our outcome.

   DECISION: only score people who gave a valid 0-3 answer to ALL nine items.
   A partial score would understate someone's true total, so we leave those
   people as missing instead of guessing.
   -------------------------------------------------------------------------- */
DROP TABLE IF EXISTS phq_scored;
CREATE TABLE phq_scored AS
SELECT
    SEQN,
    DPQ010 + DPQ020 + DPQ030 + DPQ040 + DPQ050
          + DPQ060 + DPQ070 + DPQ080 + DPQ090          AS phq9_total,
    CASE WHEN DPQ010 + DPQ020 + DPQ030 + DPQ040 + DPQ050
                    + DPQ060 + DPQ070 + DPQ080 + DPQ090 >= 10
         THEN 1 ELSE 0 END                             AS phq9_ge10,  -- 1 = moderate or worse
    -- ROBUSTNESS VERSION WITHOUT THE SLEEP QUESTION.
    -- DPQ030 asks about "trouble falling or staying asleep, or sleeping too much".
    -- Our exposure is sleep, so part of any sleep-depression link could be
    -- built into the questionnaire itself (circular). To test this we re-score
    -- with the other eight items. The cut-off is scaled from 10 (of 27) to 9
    -- (of 24), following the same proportional logic as the PHQ-8.
    CASE WHEN DPQ010 + DPQ020 + DPQ040 + DPQ050
                    + DPQ060 + DPQ070 + DPQ080 + DPQ090 >= 9
         THEN 1 ELSE 0 END                             AS phq8_nosleep_ge9
FROM dpq
WHERE DPQ010 IN (0,1,2,3) AND DPQ020 IN (0,1,2,3) AND DPQ030 IN (0,1,2,3)
  AND DPQ040 IN (0,1,2,3) AND DPQ050 IN (0,1,2,3) AND DPQ060 IN (0,1,2,3)
  AND DPQ070 IN (0,1,2,3) AND DPQ080 IN (0,1,2,3) AND DPQ090 IN (0,1,2,3);
-- The WHERE clause is what drops anyone with a refused, "don't know", or blank answer.


/* -----------------------------------------------------------------------------
   STEP 2: CLEAN SLEEP
   -----------------------------------------------------------------------------
   SLD012 = usual sleep hours on weekdays/workdays
   SLD013 = usual sleep hours on weekends/non-workdays
   Both range from 2 to 14 (14 means "14 or more"). Missing = not asked/answered.

   DECISION: use ONE weighted-average number per person, because sleep differs
   between work days and weekends:  (5 * weekday + 2 * weekend) / 7.
   We then create two groupings of that number:
     sleep_cat : 4 broad groups used in the statistical model. 7 to under 9
                 hours is the commonly recommended range, so it becomes the
                 comparison ("reference") group later.
     sleep_bin : 7 narrow 1-hour groups, used only for the chart so we can see
                 the shape of the relationship.
   The leading digit in each label ("1 <6 h") just makes labels sort correctly.
   -------------------------------------------------------------------------- */
DROP TABLE IF EXISTS sleep_clean;
CREATE TABLE sleep_clean AS
WITH s AS (
    SELECT
        SEQN,
        SLD012 AS sleep_hrs_workday,
        SLD013 AS sleep_hrs_weekend,
        (5.0 * SLD012 + 2.0 * SLD013) / 7.0 AS sleep_hrs_avg
    FROM slq
    WHERE SLD012 IS NOT NULL AND SLD013 IS NOT NULL   -- need both to average
)
SELECT
    SEQN, sleep_hrs_workday, sleep_hrs_weekend, sleep_hrs_avg,
    CASE WHEN sleep_hrs_avg <  6 THEN '1 <6 h'
         WHEN sleep_hrs_avg <  7 THEN '2 6-<7 h'
         WHEN sleep_hrs_avg <  9 THEN '3 7-<9 h'
         ELSE                         '4 9+ h' END   AS sleep_cat,
    CASE WHEN sleep_hrs_avg <  5 THEN '1 <5 h'
         WHEN sleep_hrs_avg <  6 THEN '2 5-<6 h'
         WHEN sleep_hrs_avg <  7 THEN '3 6-<7 h'
         WHEN sleep_hrs_avg <  8 THEN '4 7-<8 h'
         WHEN sleep_hrs_avg <  9 THEN '5 8-<9 h'
         WHEN sleep_hrs_avg < 10 THEN '6 9-<10 h'
         ELSE                         '7 10+ h' END  AS sleep_bin
FROM s;


/* -----------------------------------------------------------------------------
   STEP 3: CLEAN PHYSICAL ACTIVITY
   -----------------------------------------------------------------------------
   The questionnaire asks about five kinds of activity. For each one there are
   three questions: "Do you do it?" (1 = yes, 2 = no), "How many days per week?"
   (1-7), and "How many minutes on a typical day?".
       vigorous WORK        PAQ605 / PAQ610 / PAD615
       moderate WORK        PAQ620 / PAQ625 / PAD630
       walk or bike (TRANSPORT)  PAQ635 / PAQ640 / PAD645
       vigorous RECREATION  PAQ650 / PAQ655 / PAD660
       moderate RECREATION  PAQ665 / PAQ670 / PAD675
   weekly minutes for one activity = days per week x minutes per day.

   RULES WE APPLY (each CASE below follows them):
     * answered "No" (2)                      -> 0 minutes (a real zero)
     * answered "Yes" (1) with valid days/min -> days * minutes
     * refused / don't know (7, 9, 77, 99, 7777, 9999) or a missing answer -> NULL
     * more than 840 minutes (14 hours) in a single day is not believable
       -> NULL (excluded, not guessed). 14 hours is a conservative cut-off in
       line with the standard physical-activity scoring guidance.

   TOTAL ACTIVITY (mvpa_min_week) = "moderate-to-vigorous physical activity".
   Public health guidelines count 1 minute of vigorous activity as 2 minutes of
   moderate activity, so:  2 * (vigorous work + vigorous recreation)
                              + moderate work + transport + moderate recreation.
   If any one of the five pieces is missing we leave the total missing, because
   adding only some pieces would understate activity.

   We also keep a LEISURE-ONLY total (transport + recreation, no job activity).
   DECISION: leisure-only is our MAIN activity measure; the all-activity total is
   a robustness check. Why: when job activity is included, over half of adults
   land in the top group (300+ min/week; weighted 59%), so the groups stop
   separating people. Job activity also may not relate to mood the same way as
   exercising by choice (a known issue in this research area). Leisure-only
   groups are far more balanced and easier to interpret.
   -------------------------------------------------------------------------- */
DROP TABLE IF EXISTS activity_clean;
CREATE TABLE activity_clean AS
WITH pieces AS (
    SELECT
        SEQN,
        CASE WHEN PAQ605 = 2 THEN 0
             WHEN PAQ605 = 1 AND PAQ610 BETWEEN 1 AND 7 AND PAD615 BETWEEN 1 AND 840
                  THEN PAQ610 * PAD615 END AS vig_work,
        CASE WHEN PAQ620 = 2 THEN 0
             WHEN PAQ620 = 1 AND PAQ625 BETWEEN 1 AND 7 AND PAD630 BETWEEN 1 AND 840
                  THEN PAQ625 * PAD630 END AS mod_work,
        CASE WHEN PAQ635 = 2 THEN 0
             WHEN PAQ635 = 1 AND PAQ640 BETWEEN 1 AND 7 AND PAD645 BETWEEN 1 AND 840
                  THEN PAQ640 * PAD645 END AS transport,
        CASE WHEN PAQ650 = 2 THEN 0
             WHEN PAQ650 = 1 AND PAQ655 BETWEEN 1 AND 7 AND PAD660 BETWEEN 1 AND 840
                  THEN PAQ655 * PAD660 END AS vig_rec,
        CASE WHEN PAQ665 = 2 THEN 0
             WHEN PAQ665 = 1 AND PAQ670 BETWEEN 1 AND 7 AND PAD675 BETWEEN 1 AND 840
                  THEN PAQ670 * PAD675 END AS mod_rec,
        -- PAD680 = minutes of sitting on a typical day. 7777/9999 = refused/unknown.
        CASE WHEN PAD680 BETWEEN 0 AND 1320 THEN PAD680 END AS sedentary_min_day
    FROM paq
)
SELECT
    SEQN, sedentary_min_day,
    -- total moderate-equivalent minutes per week, all five pieces required
    CASE WHEN vig_work IS NOT NULL AND mod_work IS NOT NULL AND transport IS NOT NULL
              AND vig_rec IS NOT NULL AND mod_rec IS NOT NULL
         THEN 2 * (vig_work + vig_rec) + mod_work + transport + mod_rec END AS mvpa_min_week,
    -- leisure-only version (no job activity)
    CASE WHEN transport IS NOT NULL AND vig_rec IS NOT NULL AND mod_rec IS NOT NULL
         THEN 2 * vig_rec + transport + mod_rec END                        AS mvpa_leisure_min_week
FROM pieces;


/* -----------------------------------------------------------------------------
   STEP 4: OUTLIER CAP FOR WEEKLY ACTIVITY (window function + CTE)
   -----------------------------------------------------------------------------
   Even after removing impossible daily values, a few people report huge weekly
   totals (more than 80 hours of activity a week). A handful of extreme values
   can distort averages and regression lines.

   Two protections:
     (a) CATEGORIES (mvpa_leisure_cat and mvpa_cat, made in STEP 5) are not
         affected by outliers, because "300 or more minutes" absorbs every large
         value. The main model uses these.
     (b) For the continuous robustness model (activity as a number), we "winsorize":
         every value above the 99th percentile is set equal to the 99th
         percentile. We keep the person but limit their influence.

   HOW WE FIND THE 99TH PERCENTILE: SQLite has no built-in percentile function,
   so we use the window function PERCENT_RANK(). It gives each row its rank as
   a fraction from 0 to 1. The smallest value whose rank is at least 0.99 is
   our cap. The cap is calculated from the data (not typed in by hand), so the
   analysis stays reproducible if the data change.
   -------------------------------------------------------------------------- */
DROP TABLE IF EXISTS caps;
CREATE TABLE caps AS
WITH ranked AS (
    SELECT
        mvpa_min_week,
        PERCENT_RANK() OVER (ORDER BY mvpa_min_week) AS pct_rank
    FROM activity_clean
    WHERE mvpa_min_week IS NOT NULL
)
SELECT MIN(mvpa_min_week) AS mvpa_cap_p99
FROM ranked
WHERE pct_rank >= 0.99;


/* -----------------------------------------------------------------------------
   STEP 5: BUILD THE ANALYSIS-READY TABLE
   -----------------------------------------------------------------------------
   One row per examined participant. We start from DEMO (the "spine" of the
   survey) and LEFT JOIN the other tables on SEQN, so nobody is lost just
   because they are missing from one questionnaire.

   WHY WE KEEP CHILDREN AND INCOMPLETE ROWS IN THE TABLE (important):
   NHANES is a complex survey. To get correct standard errors we need the
   COMPLETE design (every stratum and sampling cluster), even for people who are
   not in our analysis. So instead of deleting people, we add a flag column,
   in_analysis (1/0), and the analysis script gives out-of-analysis people zero
   weight. This is the standard "subpopulation" method and avoids
   underestimating uncertainty.

   WHO IS IN THE ANALYSIS (in_analysis = 1)
     * age 20 or older. We use 20+ (not 18+) because the education question
       (DMDEDUC2), which we adjust for, is only asked of adults 20 and over.
     * has a valid PHQ-9 score, sleep hours, activity total, and education
       ("complete case" analysis; the amount lost is checked in the QC file).

   SURVEY DESIGN COLUMNS (needed to get correct results later)
     wt_mec = WTMEC2YR : sample weight for people who had the exam. Each person
              "represents" this many Americans.
     psu    = SDMVPSU  : masked primary sampling unit (the cluster)
     strata = SDMVSTRA : masked stratum
   -------------------------------------------------------------------------- */
DROP TABLE IF EXISTS analysis_clean;
CREATE TABLE analysis_clean AS
SELECT
    d.SEQN,

    -- survey design columns
    d.WTMEC2YR  AS wt_mec,
    d.SDMVPSU   AS psu,
    d.SDMVSTRA  AS strata,

    -- demographics, recoded from numbers into readable groups
    d.RIDAGEYR  AS age,
    CASE WHEN d.RIDAGEYR < 30 THEN '1 20-29'
         WHEN d.RIDAGEYR < 45 THEN '2 30-44'
         WHEN d.RIDAGEYR < 60 THEN '3 45-59'
         ELSE                      '4 60+' END       AS age_grp,
    CASE d.RIAGENDR WHEN 1 THEN 'Male' WHEN 2 THEN 'Female' END AS gender,
    CASE d.RIDRETH3
         WHEN 1 THEN 'Mexican American'
         WHEN 2 THEN 'Other Hispanic'
         WHEN 3 THEN 'Non-Hispanic White'
         WHEN 4 THEN 'Non-Hispanic Black'
         WHEN 6 THEN 'Non-Hispanic Asian'
         WHEN 7 THEN 'Other/Multiracial' END         AS race_eth,
    -- education: codes 7 (refused) and 9 (don't know) are not in the CASE,
    -- so they become NULL automatically. Codes 1+2 are merged because few people
    -- fall in each.
    CASE WHEN d.DMDEDUC2 IN (1,2) THEN '1 Less than high school'
         WHEN d.DMDEDUC2 = 3      THEN '2 High school/GED'
         WHEN d.DMDEDUC2 = 4      THEN '3 Some college/AA'
         WHEN d.DMDEDUC2 = 5      THEN '4 College graduate+' END AS edu_grp,

    -- outcome
    p.phq9_total,
    p.phq9_ge10,
    p.phq8_nosleep_ge9,   -- robustness outcome (PHQ-9 without the sleep item)

    -- sleep
    s.sleep_hrs_avg, s.sleep_cat, s.sleep_bin,

    -- activity
    -- activity groups follow the public-health guideline of 150 minutes/week:
    --   0 min | some but below guideline | meets guideline | well above guideline
    -- mvpa_leisure_cat (leisure only) is the MAIN measure; mvpa_cat (leisure + job)
    -- is used as a robustness check.
    a.mvpa_min_week,
    -- winsorized copy: anything above the 99th percentile cap is set to the cap
    MIN(a.mvpa_min_week, (SELECT mvpa_cap_p99 FROM caps)) AS mvpa_min_week_wins,
    CASE WHEN a.mvpa_min_week IS NULL THEN NULL
         WHEN a.mvpa_min_week = 0     THEN '1 0 min'
         WHEN a.mvpa_min_week < 150   THEN '2 1-149 min'
         WHEN a.mvpa_min_week < 300   THEN '3 150-299 min'
         ELSE                              '4 300+ min' END AS mvpa_cat,
    CASE WHEN a.mvpa_leisure_min_week IS NULL THEN NULL
         WHEN a.mvpa_leisure_min_week = 0     THEN '1 0 min'
         WHEN a.mvpa_leisure_min_week < 150   THEN '2 1-149 min'
         WHEN a.mvpa_leisure_min_week < 300   THEN '3 150-299 min'
         ELSE                                      '4 300+ min' END AS mvpa_leisure_cat,
    a.sedentary_min_day,

    -- the flag that defines who is in the analysis (see explanation above)
    CASE WHEN d.RIDAGEYR >= 20
          AND p.phq9_total      IS NOT NULL
          AND s.sleep_hrs_avg   IS NOT NULL
          AND a.mvpa_min_week   IS NOT NULL
          AND d.DMDEDUC2 IN (1,2,3,4,5)
         THEN 1 ELSE 0 END AS in_analysis
FROM demo d
LEFT JOIN phq_scored    p ON p.SEQN = d.SEQN
LEFT JOIN sleep_clean   s ON s.SEQN = d.SEQN
LEFT JOIN activity_clean a ON a.SEQN = d.SEQN
WHERE d.RIDSTATR = 2;   -- only people who completed the exam (they carry the MEC weight)

-- end of file: the table analysis_clean is what 02_weighted_analysis.py reads.
