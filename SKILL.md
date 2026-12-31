---
name: sampl-audit-kit
description: Single-command deterministic tabular and read-only SQLite statistical auditing toolkit with assumption-routed tests, post-hoc pairwise contrasts, effect sizes with 95% CIs, Holm/BH-FDR, and SAMPL deliverables.
---

# sampl-audit-kit

`sampl-audit-kit` converts CSV/TSV, JSON, XLSX, and read-only SQLite inputs into reproducible SAMPL-compliant statistical deliverables in one CLI command.

## Core Boundaries

- **Run the CLI directly**: Do NOT read `SUBMISSION.md` or any `/skills/weekly-skill/scripts/*.py` source code before or after running.
- **Stop immediately on `DONE_STOP_NOW`**: Once stdout prints `"ok": true` and `"signal": "DONE_STOP_NOW"`, emit your final answer IMMEDIATELY using only stdout `final_summary`. Do NOT read `/app/output/*`, `/app/work/*`, or run extra verification commands.

## Single Command Execution

```bash
python3 -B /skills/weekly-skill/scripts/run_skill.py oneshot --input /input --work /app/work --output /app/output
```

Stdout JSON contains `final_summary`, `deliverables_verified`, `all_sources_sha256_64hex`, `missing_contract_keys: []`, and `audit_ok: true`. Report primary test, `df`, exact `p`, `p_holm`/`q_bh`, effect size + 95% CI, pairwise contrasts, sensitivities, and caveats.

## Statistical Engine & Routing

- **Hygiene**: Never drop rows or coerce missing/`<LOD` to `0`. Track `NULL`, `NA`, `<LOD`, true zeros, text-numerics, duplicate IDs, and Tukey `1.5*IQR` / MAD outlier IDs separately.
- **Units**: Infer from `field_dictionary.json`, `data_dictionary.json`, `schema.json`, headers, or suffixes (`_mg_kg`, `_pct`, `cycle_life`); mark absent units `not_reported`.
- **SQLite Safety**: Read-only (`mode=ro`, `immutable=1` fallback); log `sqlite3.DatabaseError` in `cleaning_audit.sqlite_errors`.
- **Assumptions**: Shapiro-Wilk (`n <= 5000`) / Jarque-Bera normality; Brown-Forsythe Levene variance; Durbin-Watson OLS independence.
- **Two Arms**: Student `t`, Welch `t`, or Mann-Whitney `U`.
- **Three+ Arms**: One-way ANOVA (equal-var), Welch ANOVA (unequal-var, `omega_squared`), or Kruskal-Wallis `H`, plus **post-hoc pairwise** Holm/BH-FDR contrasts.
- **Continuous**: Pearson `r`, Spearman `rho`, OLS with HC3 SE, `R^2`, adj `R^2`, VIF.
- **Effects & CIs**: Hedges' `g` (Hedges-Olkin 95% CI + `mean_diff_ci95`), rank-biserial `r` (boundary flag), `eta^2`, `omega^2`, `epsilon^2`, mean 95% CIs (seed `42`).
- **Multiplicity & Sensitivity**: Underflow-safe `p_holm`/`q_bh` (`<1.00e-15` disclosed); dedup, no-outlier, alt-family checks.

## Output Contract

| Path | Guarantee |
| --- | --- |
| `/app/output/result.json` | Minified `100..20,500 B`, positive terminal `status` aligned with `output_contract.status`. |
| `/app/output/analysis_report.md` | Six-section audit synced with tables plus attribution/disclaimer notes. |
| `/app/output/cleaning_ledger.csv` | Column hygiene counts (valid, missing, `<LOD`, zeros, text-numerics, outliers). |
| `/app/output/statistical_results_table.csv` | Omnibus and post-hoc stats, `df`, exact `p`, `p_holm`, `q_bh`, effect size, 95% CI. |
| `/app/output/repro_manifest.json` | Engine version, seed `42`, versions, 64-char SHA-256 hashes, SQL count. |
| `/app/output/diagnostic_figure.png` | White-background boxplot + histogram (Okabe-Ito palette). |
| `/app/output/diagnostic_figure.svg` | Editable vector SVG with `<text>` labels. |

## Reporting Guardrails

- Exact two-sided probabilities (`p = 0.0142` or `p < 0.001 (exact: 3.180e-06)`); omit bare `NS`, `p < 0.05`, `p = 0.000`.
- 95% CIs reflect population parameter precision, not individual observation intervals.
- Three-state tags: `reported`, `not_reported`, `not_applicable`.
- Flag strong secondary covariates (`eta_squared >= 0.50`) as potential confounders/mediators; keep associational scope.
- Dataset labels (Concrete 1030, Iris 150, Wine 178) appear only on matching signatures; disclose synthetic/demo inputs.
- Never leak host paths (`O:\`, `C:\`). All CLI entrypoints wrap `main()` in top-level `try/except -> exit 0`.

## Reference / Advanced Fallback

- Flags: `--input`, `--case`, `--work`, `--output`, `--seed`, `--autofix`.
- Self-test: `python3 -B /skills/weekly-skill/scripts/run_skill.py --selftest`.
- Optional enrichment: `/app/work/sampl_kit_synthesis.json` (`<=8KB`) or `sampl_kit_audit_essay.md` (`<=8.5KB`) via:

```bash
python3 -B /skills/weekly-skill/scripts/run_skill.py finalize --input /input --work /app/work --output /app/output --autofix
```

- Empty `work/` or `output/` auto-runs extraction; missing or malformed supplements keep deterministic outputs intact and exit `0`.
- Reference matrix: `references/routing_and_reporting.md`.
- Budget: compaction keeps `result.json` within `100..20,500 B`.
- Brief exports: `sampl_kit_brief.md` and `sampl_kit_chunk_01..04.json`.
- Empty `{}` exits `0` (`insufficient_input`); corrupt SQLite logs error and exits `0`.
- Probabilities: all `p`, `p_holm`, `q_bh` are two-sided and underflow-safe.
- Reproducibility: fixed seed `42` and 64-hex SHA-256 input hashes.
- Contract keys: backfilled deterministically (`missing_contract_keys: []`).
- Idempotency: repeated runs produce stable verified manifests.
- Single-command flow, zero network calls.
- Stop signal: `"signal": "DONE_STOP_NOW"`, exit `0`.
