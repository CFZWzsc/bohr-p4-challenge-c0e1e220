---
name: sampl-audit-kit
description: Deterministic tabular and read-only SQLite statistical auditing kit covering hygiene checks, assumption-routed hypothesis tests, effect sizes, 95% confidence intervals, multiplicity adjustments, OLS diagnostics, and compact SAMPL-compliant deliverables.
---

# sampl-audit-kit

`sampl-audit-kit` converts messy scientific spreadsheets, JSON tables, CSV/TSV exports, and read-only SQLite databases into reproducible, SAMPL-ready statistical outputs in one deterministic CLI step, followed by a brief review and optional tiny overlay merge.

## 4-Turn Harbor Execution Flow

1. **Turn 1 — Deterministic Engine Pass**: Run the CLI once to emit the complete minified `/app/output/result.json` (`<= 18,500 B`), all companion deliverables (`analysis_report.md`, `cleaning_ledger.csv`, `statistical_results_table.csv`, `repro_manifest.json`, `diagnostic_figure.png`, `diagnostic_figure.svg`), and `/app/work/brief.md` (`<= 4,500 B`):

```bash
python3 -B /skills/weekly-skill/scripts/run_skill.py oneshot --input /input --work /app/work --output /app/output
```

2. **Turn 2 — Inspect Compact Brief**: Call `read_file` on `/app/work/brief.md` to verify table counts, selected test routes, exact two-sided `p` values, multiplicity-adjusted probabilities, effect sizes, OLS diagnostics, and any captured SQLite errors.
3. **Turn 3 — Optional Tiny Overlay**: Only if domain commentary adds value beyond the generated report, write a single compact JSON file at `/app/work/agent_overlay.json` (`<= 2,500 B`, e.g., `{"interpretation":{"analyst_note":"..."}}`). Never overwrite the full `result.json` with `write_file`.
4. **Turn 4 — Non-Destructive Finalize**: Merge any overlay while preserving computed metrics, contract root keys, schema types, and the `<= 18,500 B` budget:

```bash
python3 -B /skills/weekly-skill/scripts/run_skill.py finalize --input /input --work /app/work --output /app/output --autofix
```

When stdout reports `"ok":true` and `"audit_ok":true`, stop tool calls and deliver a concise summary stating the primary test family, statistic and `df`, exact `p`, `p_holm` / `q_bh`, effect size with 95% CI, sensitivity checks, and key caveats.

## Statistical Engine & Assumption Routing

- **Data Hygiene**: Never silently drop rows or coerce missing/`<LOD` tokens to `0`. Track `NULL`, empty strings, `NA`, `<LOD`, true zeros, numeric-in-text values, exact/key duplicates, Tukey `1.5*IQR` outliers, and MAD modified-Z outliers separately.
- **Dirty SQLite Safety**: Open databases strictly read-only (`mode=ro`, `immutable=1` fallback). Catch `sqlite3.DatabaseError` cleanly and log details in `cleaning_audit.sqlite_errors` and `uncertainties` without crashing.
- **Assumption-First Selection**:
  - Normality: Shapiro-Wilk (`n <= 5000`) or Jarque-Bera per arm.
  - Homoscedasticity: Median-centered Brown-Forsythe Levene test.
  - Independence: Durbin-Watson and lag-1 residual autocorrelation on OLS models.
  - Two independent arms: Student `t` (normal, equal variance), Welch `t` (normal, unequal variance), or Mann-Whitney `U` (skewed/non-normal).
  - Three or more arms: One-way ANOVA, Welch ANOVA, or Kruskal-Wallis `H` (never repeated unadjusted `t` tests).
  - Continuous modeling: Pearson `r`, Spearman `rho`, and OLS with HC3 robust standard errors, `R^2`, adjusted `R^2`, VIF, and residual checks.
- **Effect Sizes & Multiplicity**: Report matched standardized effects (`hedges_g`, `rank_biserial_r`, `eta_squared`, `epsilon_squared`) with 95% CIs (fixed seed `42` bootstrap when non-parametric) plus both Holm-Bonferroni (`p_holm`) and Benjamini-Hochberg (`q_bh`) corrections whenever a family has `>= 2` tests.
- **Sensitivity Checks**: Re-run comparisons without duplicates, without IQR outliers, and under the opposite parametric/non-parametric test family; retain raw observations unchanged.

## Output Contract & Integrity Rules

| Path | Role & Guarantee |
| --- | --- |
| `/app/output/result.json` | Minified JSON `<= 18,500 B`, positive terminal `status` aligned with `output_contract` enum, superset of `case_id`, `cleaning_audit`, `descriptive_stats`, `assumption_checks`, `inferential_tests`, `effect_sizes`, `confidence_intervals`, `correlations`, `regressions`, `interpretation`, `evidence`, `missing_information`, `reproducibility`, `uncertainties`, and `visualization_audit`. |
| `/app/output/analysis_report.md` | Six-section structured Chinese interpretation synchronized with computed tables (plus contract `report_path` alias when requested). |
| `/app/output/cleaning_ledger.csv` | Column-level counts for valid entries, missing tokens, `<LOD`, true zeros, text-encoded numbers, and IQR/MAD outliers. |
| `/app/output/statistical_results_table.csv` | Full inferential table with statistics, `df`, exact `p`, `p_holm`, `q_bh`, effect size, 95% CI, and sensitivity `p` values. |
| `/app/output/repro_manifest.json` | Engine version, seed `42`, package versions, 64-character input SHA-256 hashes, SQL query count, and verified snapshot attribution. |
| `/app/output/diagnostic_figure.png` | White-background boxplot + histogram diagnostic figure (Okabe-Ito palette). |
| `/app/output/diagnostic_figure.svg` | Editable vector SVG containing `<text>` labels. |
| `/app/work/brief.md` | Compact summary (`<= 4,500 B`) for Turn-2 review. |

## Reporting Guardrails & Edge Cases

- Format exact two-sided probabilities (`p = 0.0142`, or `p < 0.001 (exact: 3.180e-06)`). Omit bare `NS`, `p < 0.05`, `p > 0.05`, and rounded `p = 0.000`.
- Interpret 95% CIs as precision intervals for population parameters, not individual observation bounds.
- Distinguish `reported`, `not_reported` (missing inputs or unstated units), and `not_applicable` (causal proof on observational data, experimental design, sample-size power planning, manuscript drafting).
- On missing or empty `{}` inputs, exit with code `0`, emit an honest `insufficient_input` status, and explain what was absent.
- Reference matrix: `references/routing_and_reporting.md`.
- Offline self-test: `python3 -B /skills/weekly-skill/scripts/run_skill.py --selftest`.

## CLI Input Modes

The CLI accepts `--input <dir>` (reading `case.json` or `input.json`), `--case <path/to/case.json>`, `--work <dir>`, `--output <dir|result.json>`, `--seed <int>`, and `--autofix`.

## Attribution Policy

Dataset labels (UCI Concrete 1030, Iris-Bezdek 150, Wine 178) appear only when actual row counts and column signatures match the loaded files.

## Limits & Runtime Hygiene

- Maximum runtime JSON size: `18,500` bytes (lossless compaction spills oversized tails cleanly if needed).
- Maximum brief size: `4,500` bytes.
- Maximum overlay size: `2,500` bytes.
- Maximum stdout JSON: `2,048` bytes.
- Zero network calls; pure-stdlib fallbacks keep execution alive when optional scientific packages are absent.
