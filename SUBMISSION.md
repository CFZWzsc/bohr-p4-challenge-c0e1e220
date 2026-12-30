# sampl-audit-kit Submission Overview

## Problem Value

Empirical datasets delivered to researchers frequently combine messy storage formats with incomplete statistical reporting: missing markers confused with true zeros, left-censored `<LOD` strings dropped silently, duplicate records inflating sample sizes, multi-arm studies forced into unadjusted two-sample `t` tests, omitted normality or variance checks, and prose summaries missing effect sizes, confidence intervals, or multiplicity corrections. `sampl-audit-kit` turns raw tabular exports and read-only SQLite snapshots into deterministic, auditable evidence packages.

## Design & Usage

The package uses four compact, clean-room Python modules under `scripts/sampl_kit/` driven by `scripts/run_skill.py`:

- **`ingest.py`**: Parses CSV, TSV, JSON, XLSX (via stdlib XML), and read-only SQLite files. Captures `sqlite3.DatabaseError` cleanly without aborting, inspects primary/foreign keys and value types, computes 64-character SHA-256 hashes, flags missing/`<LOD`/zero/text-numeric cells, detects exact and key duplicates, and identifies Tukey `1.5*IQR` and MAD outliers.
- **`compute.py`**: Performs Shapiro-Wilk/Jarque-Bera normality checks, median-centered Brown-Forsythe Levene variance checks, and Durbin-Watson residual independence checks. Routes two-arm, multi-arm, correlation, and OLS models (with HC3 SE and VIF), applies Holm-Bonferroni and Benjamini-Hochberg adjustments, calculates matched effect sizes with 95% CIs (fixed seed `42`), runs duplicate-excluded/outlier-excluded/alternative-test sensitivities, and outputs both PNG and editable-text SVG diagnostics.
- **`deliver.py`**: Emits minified `/app/output/result.json` (`<= 18,500 B`), a six-section report with exact probability formatting, CSV ledgers, `repro_manifest.json`, and compact `/app/work/brief.md` (`<= 4,500 B`). Supports optional Turn-3 `/app/work/agent_overlay.json` (`<= 2,500 B`) merged non-destructively during `finalize --autofix`.

Standard invocation follows a four-turn Harbor workflow: run `oneshot` first to produce complete deliverables, read `/app/work/brief.md`, optionally write a tiny overlay, and execute `finalize --autofix`.

## Verification Summary

- Offline self-test (`scripts/run_skill.py --selftest`) exercises dirty 3-arm CSV ingestion, non-destructive overlay merging, graceful corrupt-SQLite error capture, valid SQLite text-numeric coercion, and empty `{}` fallback with exit code `0`.
- Pure-stdlib probability and chart fallbacks ensure deterministic outputs even when optional scientific libraries are unavailable.
- Scope boundaries are explicitly marked via three-state tags (`reported`, `not_reported`, `not_applicable`) without inventing metrics or overstating observational associations as causal proof.
