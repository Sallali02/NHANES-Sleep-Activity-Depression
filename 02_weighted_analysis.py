"""
02_weighted_analysis.py
=======================
STEP 2 of the project: survey-weighted analysis of NHANES 2017-2018.

QUESTION: Are short/long sleep and low leisure-time physical activity associated
with depressive symptoms (PHQ-9 >= 10) among US adults aged 20+?

Run order:  00_load_nhanes.py  ->  (this script runs 01_build_and_clean.sql itself)  ->  02_weighted_analysis.py

WHY "WEIGHTED"? (read this first)
---------------------------------
NHANES is NOT a simple random sample. It deliberately over-samples some groups
(e.g., Hispanic, Black, and Asian Americans, older adults) and samples people in
clusters (neighbourhood-like "primary sampling units", PSUs) within regions
("strata"). Two consequences:
  1. WEIGHTS. Each person carries a weight = how many Americans they stand for.
     Ignoring weights would describe the survey sample, not the US population.
  2. DESIGN-BASED STANDARD ERRORS. People in the same cluster resemble each
     other, so we have less independent information than the row count suggests.
     Ordinary standard errors would be too small. We use the standard fix
     (Taylor linearisation by stratum and PSU), the same method used by the R
     'survey' package and Stata 'svy'.
We then check the logistic-regression standard errors with a second, independent
method (a delete-one-PSU jackknife). If both agree, we can trust them.

SUBPOPULATION RULE: our analysis group (adults with complete data) is only part
of the survey. To keep the standard errors honest we do NOT delete everyone else;
we give them weight 0 ("domain estimation"). That keeps the full design intact.
"""
import os
import sqlite3
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)

# ----------------------------------------------------------------------------
# 1. LOAD THE ANALYSIS TABLE (rebuild it from the SQL so the pipeline is repeatable)
# ----------------------------------------------------------------------------
con = sqlite3.connect("nhanes.db")
con.executescript(open("01_build_and_clean.sql").read())
df = pd.read_sql("SELECT * FROM analysis_clean", con).reset_index(drop=True)

# Domain weight: real weight for people in the analysis, 0 for everyone else.
df["w"] = df["wt_mec"] * df["in_analysis"]
dom = df["in_analysis"] == 1

# Degrees of freedom for confidence intervals = number of PSUs - number of strata.
# (30 PSUs - 15 strata = 15). A t-distribution with 15 df is slightly wider than
# the normal curve, which is the correct, more cautious choice with so few clusters.
N_STRATA = df["strata"].nunique()
N_PSU = df.groupby(["strata", "psu"]).ngroups
DF = N_PSU - N_STRATA
TCRIT = stats.t.ppf(0.975, DF)
print(f"Design: {N_STRATA} strata, {N_PSU} PSUs, df = {DF}, t critical = {TCRIT:.3f}")
print(f"Analysis sample: {dom.sum():,} adults representing {df.loc[dom,'w'].sum()/1e6:,.1f} million US adults\n")


# ----------------------------------------------------------------------------
# 2. VARIANCE ENGINE (the survey-statistics part)
# ----------------------------------------------------------------------------
def design_variance(u):
    """
    Variance of a weighted total, given per-person 'influence' values u
    (a vector, or a matrix with one column per parameter).

    Method: add up u within each PSU, then measure how much PSU totals vary
    inside each stratum. With n_h PSUs in stratum h:
        Var = sum over strata of  n_h/(n_h - 1) * sum over PSUs (total - stratum mean)^2
    Because every PSU in the full design is included (people outside the
    analysis contribute u = 0), this is the correct subpopulation variance.
    """
    u = np.asarray(u, dtype=float)
    if u.ndim == 1:
        u = u[:, None]
    tot = pd.DataFrame(u).groupby([df["strata"].values, df["psu"].values]).sum()
    k = u.shape[1]
    cov = np.zeros((k, k))
    for _, g in tot.groupby(level=0):
        n_h = len(g)
        centred = g.values - g.values.mean(axis=0)
        cov += n_h / (n_h - 1) * centred.T @ centred
    return cov


def weighted_mean(y, mask):
    """
    Weighted mean of y among people where mask is True (a 'domain' estimate).
    For a 0/1 variable this is a PROPORTION (prevalence).
    Returns estimate, standard error, 95% CI, and the unweighted n.
    """
    d = (mask & dom).values.astype(float)          # 1 if in the group AND in the analysis
    yy = np.nan_to_num(y.values.astype(float))     # NaNs only exist outside the domain
    wd = df["w"].values * d
    est = (wd * yy).sum() / wd.sum()
    # Linearisation of a ratio estimator: influence of each person on the mean
    u = wd * (yy - est) / wd.sum()
    se = float(np.sqrt(design_variance(u)[0, 0]))
    return est, se, est - TCRIT * se, est + TCRIT * se, int(d.sum())


def prevalence_table(var, outcome="phq9_ge10", pct=True):
    """Weighted outcome by each level of a grouping variable."""
    rows = []
    for level in sorted(df.loc[dom, var].dropna().unique()):
        est, se, lo, hi, n = weighted_mean(df[outcome], df[var] == level)
        # share of the US adult population in this group
        share = weighted_mean((df[var] == level).astype(float), pd.Series(True, index=df.index))[0]
        k = 100 if pct else 1
        rows.append({"variable": var, "level": level[2:] if level[:1].isdigit() else level,
                     "n_unweighted": n, "pct_of_adults": round(100 * share, 1),
                     "estimate": round(k * est, 2), "se": round(k * se, 2),
                     "ci_low": round(k * max(lo, 0), 2), "ci_high": round(k * hi, 2)})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# 3. HEADLINE NUMBERS AND DESCRIPTIVES
# ----------------------------------------------------------------------------
est, se, lo, hi, n = weighted_mean(df["phq9_ge10"], pd.Series(True, index=df.index))
print(f"Overall: {100*est:.1f}% of US adults 20+ have PHQ-9 >= 10 (95% CI {100*lo:.1f} to {100*hi:.1f})")
m, mse, mlo, mhi, _ = weighted_mean(df["phq9_total"], pd.Series(True, index=df.index))
print(f"Mean PHQ-9 score: {m:.2f} (95% CI {mlo:.2f} to {mhi:.2f})\n")

# Weighted % with PHQ-9 >= 10 for every grouping variable (our "Table 1")
group_vars = ["sleep_cat", "mvpa_leisure_cat", "mvpa_cat", "age_grp", "gender", "race_eth", "edu_grp"]
table1 = pd.concat([prevalence_table(v) for v in group_vars], ignore_index=True)
table1 = table1.rename(columns={"estimate": "pct_phq9_ge10"})
table1.to_csv("results/table1_depression_prevalence_by_group.csv", index=False)
print("Weighted % with PHQ-9 >= 10, by group:")
print(table1.drop(columns=["se"]).to_string(index=False), "\n")

# Finer sleep bins, used for the chart so we can see the SHAPE of the relationship
sleep_bins = prevalence_table("sleep_bin").rename(columns={"estimate": "pct_phq9_ge10"})
sleep_bins.to_csv("results/depression_prevalence_by_sleep_hour_bin.csv", index=False)


# ----------------------------------------------------------------------------
# 4. SURVEY-WEIGHTED LOGISTIC REGRESSION
# ----------------------------------------------------------------------------
# Outcome: PHQ-9 >= 10 (1/0). Results are reported as ODDS RATIOS (OR):
#   OR = 1  -> no difference from the comparison ("reference") group
#   OR > 1  -> higher odds of depressive symptoms than the reference group
# "Adjusted" means we hold age, gender, race/ethnicity and education constant, so
# a sleep difference is not just a hidden age or education difference.
REFERENCE = {                       # comparison group for each categorical variable
    "sleep_cat": "3 7-<9 h",        # the recommended sleep range
    "mvpa_leisure_cat": "3 150-299 min",   # meets the public-health guideline
    "mvpa_cat": "3 150-299 min",
    "age_grp": "1 20-29",
    "gender": "Male",
    "race_eth": "Non-Hispanic White",
    "edu_grp": "4 College graduate+",
}


def design_matrix(cat_vars, num_vars=()):
    """Intercept + one 0/1 column per non-reference level + any numeric columns."""
    X = pd.DataFrame({"Intercept": 1.0}, index=df.index)
    for v in cat_vars:
        levels = [l for l in sorted(df.loc[dom, v].dropna().unique()) if l != REFERENCE[v]]
        for l in levels:
            X[f"{v}: {l[2:] if l[:1].isdigit() else l}"] = (df[v] == l).astype(float)
    for v in num_vars:
        X[v] = df[v].astype(float)
    return X


def svy_logit(X, y="phq9_ge10"):
    """
    Weighted logistic regression with design-based standard errors.
    Point estimates: maximise the weighted likelihood (freq_weights).
    Standard errors: 'sandwich' formula using stratum/PSU (see design_variance).
        Var(beta) = A^-1  B  A^-1
        A = X' W p(1-p) X   (how curved the likelihood is)
        B = design variance of the weighted score contributions
    """
    keep = dom & X.notna().all(axis=1)
    fit = sm.GLM(df.loc[keep, y], X.loc[keep], family=sm.families.Binomial(),
                 freq_weights=df.loc[keep, "w"]).fit()
    beta = fit.params.values
    Xv = X.fillna(0).values
    p = 1 / (1 + np.exp(-(Xv @ beta)))
    w = df["w"].values * keep.values
    A = Xv.T @ (Xv * (w * p * (1 - p))[:, None])
    scores = Xv * (w * (np.nan_to_num(df[y].values.astype(float)) - p))[:, None]
    B = design_variance(scores)
    Ainv = np.linalg.inv(A)
    cov = Ainv @ B @ Ainv
    se = np.sqrt(np.diag(cov))
    return pd.DataFrame({"term": X.columns, "beta": beta, "se": se}), keep, fit


def jackknife_se(X, y="phq9_ge10"):
    """
    INDEPENDENT CHECK on the standard errors (delete-one-PSU jackknife).
    Re-fit the model 30 times, each time leaving out one PSU and up-weighting
    the other PSU in the same stratum. How much the estimates move tells us
    the uncertainty, without using the linearisation formula above.
    """
    base_w = df["w"].values.copy()
    keep = (dom & X.notna().all(axis=1)).values
    ybin = df[y].values.astype(float)
    full = sm.GLM(ybin[keep], X.values[keep], family=sm.families.Binomial(),
                  freq_weights=base_w[keep]).fit().params
    var = np.zeros(len(full))
    for s, g in df.groupby("strata"):
        psus = g["psu"].unique()
        n_h = len(psus)
        for j in psus:
            w2 = base_w.copy()
            in_s = (df["strata"] == s).values
            w2[in_s & (df["psu"] == j).values] = 0                       # drop this PSU
            w2[in_s & (df["psu"] != j).values] *= n_h / (n_h - 1)        # up-weight the rest
            b = sm.GLM(ybin[keep], X.values[keep], family=sm.families.Binomial(),
                       freq_weights=w2[keep]).fit().params
            var += (n_h - 1) / n_h * (b - full) ** 2
    return np.sqrt(var)


def odds_ratios(coefs, label):
    out = coefs.copy()
    out["OR"] = np.exp(out["beta"])
    out["ci_low"] = np.exp(out["beta"] - TCRIT * out["se"])
    out["ci_high"] = np.exp(out["beta"] + TCRIT * out["se"])
    out["p_value"] = 2 * (1 - stats.t.cdf(np.abs(out["beta"] / out["se"]), DF))
    out["model"] = label
    return out.round(4)


# --- Model 1: UNADJUSTED. Sleep and leisure activity only.
X1 = design_matrix(["sleep_cat", "mvpa_leisure_cat"])
c1, keep1, fit1 = svy_logit(X1)
# --- Model 2: ADJUSTED (main model). Adds age, gender, race/ethnicity, education.
cats = ["sleep_cat", "mvpa_leisure_cat", "age_grp", "gender", "race_eth", "edu_grp"]
X2 = design_matrix(cats)
c2, keep2, fit2 = svy_logit(X2)
# --- Model 3 (robustness): count job activity too (total activity categories).
X3 = design_matrix(["sleep_cat", "mvpa_cat", "age_grp", "gender", "race_eth", "edu_grp"])
c3, _, _ = svy_logit(X3)
# --- Model 4 (robustness): activity as a continuous number, winsorised at the 99th
#     percentile (see STEP 4 of the SQL), expressed per 150 minutes/week.
df["mvpa_per150"] = df["mvpa_min_week_wins"] / 150.0
X4 = design_matrix(["sleep_cat", "age_grp", "gender", "race_eth", "edu_grp"], ["mvpa_per150"])
c4, _, _ = svy_logit(X4)

# --- Model 5 (robustness): same as the main model, but the outcome is re-scored
#     WITHOUT the PHQ-9 sleep question, so the sleep result cannot be an artefact
#     of the questionnaire asking about sleep (see STEP 1 of the SQL).
c5, _, _ = svy_logit(X2, y="phq8_nosleep_ge9")

results = pd.concat([odds_ratios(c1, "1 Unadjusted (leisure activity)"),
                     odds_ratios(c2, "2 Adjusted MAIN (leisure activity)"),
                     odds_ratios(c3, "3 Adjusted, total activity incl. job"),
                     odds_ratios(c4, "4 Adjusted, continuous activity (winsorised)"),
                     odds_ratios(c5, "5 Adjusted, outcome without PHQ sleep item")],
                    ignore_index=True)
results.to_csv("results/logistic_odds_ratios_all_models.csv", index=False)

# --- Check the standard errors with the independent jackknife.
jk = jackknife_se(X2)
check = pd.DataFrame({"term": X2.columns, "se_linearisation": c2["se"].round(4),
                      "se_jackknife": jk.round(4)})
check["ratio"] = (check["se_jackknife"] / check["se_linearisation"]).round(2)
check.to_csv("results/standard_error_cross_check.csv", index=False)

main = results[results.model.str.startswith("2")]
print("MAIN MODEL (adjusted odds ratios; reference groups in brackets):")
print(main[main.term != "Intercept"][["term", "OR", "ci_low", "ci_high", "p_value"]].to_string(index=False))
print("\nSE cross-check (jackknife / linearisation):",
      f"median ratio {check.ratio.median():.2f}, range {check.ratio.min():.2f} to {check.ratio.max():.2f}")
print("\nRobustness models, key terms:")
rb = results[(results.model.str[0].isin(["1", "3", "4", "5"])) &
             (results.term.str.contains("sleep_cat|mvpa"))]
print(rb[["model", "term", "OR", "ci_low", "ci_high", "p_value"]].to_string(index=False))


# ----------------------------------------------------------------------------
# 5. CHARTS
# ----------------------------------------------------------------------------
BLUE, INK, MUTED, GRID = "#257de0", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED})


def tidy(ax):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


# Chart 1: depression prevalence by hours of sleep
fig, ax = plt.subplots(figsize=(8, 4.6), dpi=200)
labels = sleep_bins["level"].str.replace(" h", "", regex=False)
x = np.arange(len(sleep_bins))
ax.bar(x, sleep_bins["pct_phq9_ge10"], width=0.55, color=BLUE)
ax.errorbar(x, sleep_bins["pct_phq9_ge10"],
            yerr=[sleep_bins["pct_phq9_ge10"] - sleep_bins["ci_low"],
                  sleep_bins["ci_high"] - sleep_bins["pct_phq9_ge10"]],
            fmt="none", ecolor=INK, elinewidth=1.2, capsize=3)
for xi, v, hi_ in zip(x, sleep_bins["pct_phq9_ge10"], sleep_bins["ci_high"]):
    ax.text(xi, hi_ + 0.6, f"{v:.1f}%", ha="center", fontsize=9, color=INK)
ax.set_xticks(x, labels)
ax.set_xlabel("Average nightly sleep (hours)")
ax.set_ylabel("% of adults with PHQ-9 of 10 or more")
# Title and subtitle are placed with fig.text so they never overlap the plot area
fig.text(0.015, 0.955, "Depressive symptoms are most common at the sleep extremes",
         fontsize=12, fontweight="bold", va="top")
fig.text(0.015, 0.895, "US adults 20+, NHANES 2017-2018, survey-weighted. Whiskers show 95% confidence intervals.",
         fontsize=8, color=MUTED, va="top")
tidy(ax)
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig("figures/depression_by_sleep_hours.png")
plt.close(fig)

# Chart 2: forest plot of adjusted odds ratios for sleep and activity
sel = main[main.term.str.startswith(("sleep_cat", "mvpa_leisure_cat"))].copy()
sel["label"] = sel["term"].str.replace("sleep_cat: ", "Sleep ", regex=False) \
                           .str.replace("mvpa_leisure_cat: ", "Leisure activity ", regex=False)
sel = sel.iloc[::-1].reset_index(drop=True)
fig, ax = plt.subplots(figsize=(8, 4.2), dpi=200)
ax.axvline(1, color=MUTED, linewidth=1)
yy = np.arange(len(sel))
ax.hlines(yy, sel["ci_low"], sel["ci_high"], color=INK, linewidth=1.4)
ax.plot(sel["OR"], yy, "o", color=BLUE, markersize=8, markeredgecolor="white", markeredgewidth=1.5)
for yi, r in zip(yy, sel.itertuples()):
    ax.text(r.ci_high * 1.08, yi, f"{r.OR:.2f}  ({r.ci_low:.2f} to {r.ci_high:.2f})",
            va="center", fontsize=8.5, color=INK)
ax.set_yticks(yy, sel["label"])
ax.set_xscale("log")
ax.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
ax.set_xlim(0.4, 9)
ax.set_xlabel("Adjusted odds ratio (log scale); 1 = same as reference group")
fig.text(0.015, 0.955, "Odds of depressive symptoms vs. reference groups",
         fontsize=12, fontweight="bold", va="top")
fig.text(0.015, 0.893, "Reference: sleep 7 to under 9 h; leisure activity 150-299 min/week. "
         "Adjusted for age, gender, race/ethnicity, education.",
         fontsize=8, color=MUTED, va="top")
from matplotlib.ticker import NullFormatter, NullLocator
ax.xaxis.set_minor_locator(NullLocator())   # remove cluttered minor log ticks
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.xaxis.grid(True, color=GRID, linewidth=0.8)
ax.set_axisbelow(True)
ax.tick_params(length=0)
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig("figures/adjusted_odds_ratios.png")
plt.close(fig)
print("\nSaved tables to results/ and charts to figures/")
