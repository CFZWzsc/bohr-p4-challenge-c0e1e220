# Demo Task: Synthetic Li-ion Electrolyte Cycle Life Audit

Evaluate three electrolyte formulations (`StdEC`, `AddVC`, `Fluoro`) using `cycle_life_sample.csv`.

1. Inspect missing markers, `<LOD` values, genuine zeros, text-encoded numbers, duplicate rows, and extreme outliers without silent deletion.
2. Run assumption checks (normality, Brown-Forsythe Levene homoscedasticity) before selecting parametric vs non-parametric tests.
3. Report exact two-sided `p` values, Holm-Bonferroni & BH-FDR adjustments, standardized effect sizes with 95% CIs, and OLS diagnostics for `cycle_life`.
4. Deliver `result.json` (`<= 18,500 B`), `analysis_report.md`, CSV ledgers, `repro_manifest.json`, and diagnostic figures under `/app/output/`.
