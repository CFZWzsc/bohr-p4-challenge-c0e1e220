# Statistical Routing, Reporting, and Dirty-Data Reference

## 1. Assumption Checks & Test Selection Matrix

| Design | Normality Check | Variance / Structure Check | Primary Test | Sensitivity Pair | Effect Size (95% CI) |
| --- | --- | --- | --- | --- | --- |
| Two independent groups | Shapiro-Wilk (`n <= 5000`) / Jarque-Bera | Brown-Forsythe Levene (median-centered) | Normal & equal var: Student `t`; Normal & unequal var: Welch `t`; Skewed/non-normal: Mann-Whitney `U` | Opposite parametric/non-parametric | Hedges' `g` (parametric) / rank-biserial `r` (non-parametric) |
| Three or more independent groups | Per-group Shapiro-Wilk / Jarque-Bera | Brown-Forsythe Levene | Normal & equal var: One-way ANOVA `F`; Normal & unequal var: Welch ANOVA; Non-normal: Kruskal-Wallis `H` | Kruskal-Wallis or ANOVA + post-hoc Holm/BH | Partial `eta^2` / `omega^2` / `epsilon^2` |
| Paired / repeated measurements | Difference-score normality | Missing pair exclusion with count logged | Normal: paired `t`; Non-normal: Wilcoxon signed-rank | Opposite paired test | Cohen's `d_z` / matched-pairs rank-biserial `r` |
| Categorical contingency table | Expected cell count check | Minimum expected count `< 5` in 2x2 | 2x2 low expected: Fisher exact; otherwise Pearson chi-square | Continuity / G-test note | Cramer's `V` |
| Continuous multivariate | Residual Jarque-Bera | Independence (lag-1 autocorrelation / Durbin-Watson) & VIF | Pearson `r` + Spearman `rho` + OLS with HC3 SE | Rank correlation vs OLS | `r`, `rho`, `R^2`, adjusted `R^2`, beta 95% CI |

Never collapse three or more arms into repeated two-sample `t` tests without omnibus control and multiplicity correction.

## 2. Multiplicity & Exact Probability Formatting

- Apply both Holm-Bonferroni (`p_holm`) and Benjamini-Hochberg FDR (`q_bh`) whenever a family contains `>= 2` tests.
- Report exact two-sided `p` values: `p = 0.0142` for `p >= 0.001`; `p < 0.001 (exact: 3.180e-06)` for tiny values.
- Avoid bare `NS`, `p < 0.05`, `p > 0.05`, or rounded `p = 0.000` in prose and tables.
- Explain 95% confidence intervals as precision bounds for the target population parameter, not prediction ranges for single observations.

## 3. Dirty SQLite & Tabular Hygiene

- Open SQLite databases strictly read-only (`mode=ro&immutable=1` fallback).
- Catch `sqlite3.DatabaseError` cleanly and record the table/file error in `uncertainties` and `cleaning_audit.sqlite_errors` without aborting execution.
- Inspect `sqlite_master` tables/views, `PRAGMA table_info`, `PRAGMA foreign_key_check`, and `typeof()` distributions to surface numeric values stored as `TEXT`.
- Separate missing markers (`NULL`, `""`, `NA`, `NaN`), left-censored strings (`<LOD`, `<LOQ`), genuine zeros (`0`), and numeric-in-text entries. Never silently coerce missing or `<LOD` entries to `0`.
- Retain raw rows untouched; quantify impact via duplicate-excluded and outlier-excluded sensitivity columns (`Tukey 1.5*IQR` and modified Z via `MAD`).

## 4. Three-State Honesty & Attribution

- `reported`: directly observed from input files with source location.
- `not_reported`: omitted from source files (for example missing units or missing metadata); never impute or invent values.
- `not_applicable`: outside scope (study design, sample-size power planning, manuscript drafting, causal proof on observational data).
- Emit dataset provenance labels (UCI Concrete 1030, Iris-Bezdek 150, Wine 178) only when observed row counts and schemas actually match.
