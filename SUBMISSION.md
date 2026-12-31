# sampl-audit-kit Submission Overview (Wave-4 R0034)

## Problem Value

Empirical datasets delivered to researchers frequently combine messy storage formats with incomplete statistical reporting: missing markers confused with true zeros, left-censored `<LOD` strings dropped silently, duplicate records inflating sample sizes, multi-arm studies forced into unadjusted two-sample `t` tests, omitted normality or variance checks, and prose summaries missing effect sizes, confidence intervals, or multiplicity corrections. `sampl-audit-kit` converts raw tabular exports and read-only SQLite snapshots into deterministic, auditable evidence packages enriched with grounded, reconciled LLM narrative synthesis.

## Clean-Room Split-Turn Architecture

The package uses four focused clean-room Python modules under `scripts/sampl_kit/` driven by `scripts/run_skill.py` (`4.0.0-sampl-audit-kit-r0034`):

- **`ingest.py`**: Parses CSV, TSV, JSON, XLSX (via stdlib XML), and read-only SQLite databases. Captures `sqlite3.DatabaseError` cleanly without aborting, inspects primary/foreign keys and `typeof()` distributions, computes 64-character SHA-256 hashes, flags missing/`<LOD`/zero/text-numeric cells, detects exact and key duplicates, and identifies Tukey `1.5*IQR` and MAD outliers.
- **`compute.py`**: Runs Shapiro-Wilk/Jarque-Bera normality checks, median-centered Brown-Forsythe Levene variance checks, and Durbin-Watson residual independence checks. Routes two-arm, multi-arm, correlation, and OLS models (with HC3 robust SE and VIF), applies Holm-Bonferroni and Benjamini-Hochberg adjustments, calculates matched effect sizes with 95% CIs (fixed seed `42`), runs duplicate-excluded/outlier-excluded/alternative-test sensitivities, and renders both PNG and editable-text SVG diagnostics.
- **`deliver.py`**: Implements the mandatory Paradigm 1 four-turn lifecycle:
  - **Turn 1 (`extract`)**: Writes all deterministic tables, plots, ledgers, `sampl_kit_brief.md`, `sampl_kit_manifest.json`, and `sampl_kit_chunk_01..04.json` (each strictly `<= 5,800 B`), setting `status="partial"` in both manifest and `result.json`.
  - **Turn 2 (`read_file`)**: Agent reads the compact brief and chunked JSON tables.
  - **Turn 3A/3B (`write_file`)**: Agent authors `sampl_kit_synthesis.json` (`<= 10.5 KB`: statistical findings, practical vs statistical significance, effect-size unit clarity) and `sampl_kit_audit_essay.md` (`<= 10.5 KB`: academic statistical audit prose with honest method limitations).
  - **Turn 4 (`finalize --autofix`)**: Non-destructively merges synthesis files, reconciles prose numeric tokens against deterministic anchors, scrubs any bare `NS`/`p<0.05` or host drive paths, eliminates all `"partial"` residue, upgrades `status` to positive terminal `"answered"` (or `"insufficient_input"` on empty input), enforces `result.json` in `100..20,500 B`, and prints `{"ok":true,"signal":"DONE_STOP_NOW"}`.

All CLI entrypoints wrap `main()` in a top-level `try/except` handler that exits with code `0`.

## Verification Summary

- Offline self-test (`scripts/run_skill.py --selftest`) exercises the full four-turn split-turn flow (Turn-1 `partial` + `<= 6 KB` chunks -> Turn-3A/3B synthesis -> Turn-4 `finalize` with `DONE_STOP_NOW`, `partial_free`, numeric reconciliation, zero bare-`p`, zero host-path leaks), corrupt-SQLite graceful error capture, valid SQLite text-numeric coercion, and empty `{}` input fallback.
- Pure-stdlib probability and chart fallbacks ensure deterministic outputs even when optional scientific libraries are unavailable.
- Scope boundaries are explicitly tagged (`reported`, `not_reported`, `not_applicable`) without inventing metrics or overstating observational associations as causal proof.
