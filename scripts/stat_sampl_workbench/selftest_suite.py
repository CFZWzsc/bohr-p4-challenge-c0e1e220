# -*- coding: utf-8 -*-
"""Seven-scenario adversarial clean-room self-test suite for stat_sampl_workbench."""
from __future__ import annotations

import csv
import json
import random
import sqlite3
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from . import RESULT_BYTE_LIMIT
from .prose_table_auditor import CompactionPipeline, ProseTableAuditor
from .sampl_inference_core import SamplInferenceEngine, build_initial_result_payload
from .tabular_sqlite_sniffer import TabularSqliteSniffer, emit_profile_artifacts


@dataclass
class ScenarioOutcome:
    name: str
    passed: bool
    detail: str


class WorkbenchSelfTest:
    """Executes all 7 clean-room verification scenarios inside an isolated temporary sandbox."""

    def run_all(self) -> dict[str, Any]:
        outcomes: list[ScenarioOutcome] = []
        with tempfile.TemporaryDirectory(prefix="sampl_wb_r32_st_") as tmp_root:
            root = Path(tmp_root)
            outcomes.append(self._scenario_1_sqlite_skewed_6class(root / "s1_sqlite"))
            outcomes.append(self._scenario_2_anova_welch_zerovar(root / "s2_anova_welch"))
            outcomes.append(self._scenario_3_ols_cooksd_target_corr(root / "s3_ols"))
            outcomes.append(self._scenario_4_linter_and_negation(root / "s4_lint"))
            outcomes.append(self._scenario_5_degraded_and_corrupt_sqlite(root / "s5_degraded"))
            outcomes.append(self._scenario_6_multitable_compaction(root / "s6_compact"))
            outcomes.append(self._scenario_7_inline_case_and_hoist(root / "s7_inline"))

        all_ok = all(o.passed for o in outcomes)
        return {
            "stage": "selftest",
            "ok": all_ok,
            "passed": sum(1 for o in outcomes if o.passed),
            "total": len(outcomes),
            "scenarios": [{"name": o.name, "ok": o.passed, "detail": o.detail} for o in outcomes],
        }

    def _run_pipeline(
        self, in_dir: Path, work_dir: Path, out_dir: Path, render_plots: bool = False
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        sniff = TabularSqliteSniffer(in_dir).run()
        emit_profile_artifacts(sniff, work_dir)
        engine = SamplInferenceEngine(sniff)
        bundle = engine.execute_all(work_dir, out_dir, render_plots=render_plots)
        init_res = build_initial_result_payload(bundle)
        (out_dir / "result.json").write_text(
            json.dumps(init_res, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8"
        )
        auditor = ProseTableAuditor(in_dir, work_dir, out_dir)
        receipt = auditor.audit(autofix=True)
        return bundle, receipt.to_compact_dict()

    def _scenario_1_sqlite_skewed_6class(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        db_path = in_d / "assay_records.db"
        conn = sqlite3.connect(db_path)
        conn.execute("CREATE TABLE cohorts (cohort_id INTEGER PRIMARY KEY, arm_name TEXT NOT NULL)")
        conn.executemany("INSERT INTO cohorts VALUES (?, ?)", [(1, "Vehicle"), (2, "Treated")])
        conn.execute(
            "CREATE TABLE assay_reads (sample_id INTEGER, cohort_id INTEGER, biomarker_ng_ml REAL, "
            "secondary_score REAL, FOREIGN KEY(cohort_id) REFERENCES cohorts(cohort_id))"
        )
        veh = [1.2, 1.4, 1.5, 1.7, 1.9, 2.0, 2.1, 2.3, 2.5, 2.8, 3.1, 3.4, 4.9, 8.8, 38.5, 0.0]
        trt = [5.1, 5.4, 5.8, 6.2, 6.5, 7.0, 7.3, 7.9, 8.5, 9.2, 10.4, 12.1, 15.6, 22.0, 68.0, 82.0]
        rows: list[tuple[Any, ...]] = []
        sid = 100
        for idx, v in enumerate(veh):
            sid += 1
            val = str(v) if idx == 2 else v
            rows.append((sid, 1, val, round(10.0 + idx * 0.4, 2)))
        for idx, v in enumerate(trt):
            sid += 1
            rows.append((sid, 2, v, round(16.0 + idx * 0.5, 2)))
        rows.append((101, 1, 1.2, 10.0))  # exact duplicate
        rows.append((990, 1, None, 11.1))  # SQL NULL
        rows.append((991, 2, "", 12.2))  # empty string
        rows.append((992, 2, "<LOD", 13.3))  # left-censored <LOD
        rows.append((993, 2, -999, 14.4))  # sentinel
        conn.executemany("INSERT INTO assay_reads VALUES (?, ?, ?, ?)", rows)
        conn.commit()
        conn.close()

        (in_d / "case.json").write_text(
            json.dumps(
                {
                    "case_id": "st-sqlite-6class",
                    "group_column": "arm_name",
                    "target_columns": ["biomarker_ng_ml", "secondary_score"],
                    "output_contract": {
                        "case_id": "string",
                        "status": {"type": "string", "enum": ["answered", "partial", "insufficient_input"]},
                        "cleaning_audit": "object",
                        "inferential_tests": "list",
                        "visualization_audit": "object",
                        "evidence": "list",
                        "report_path": {"type": "path", "value": "statistical-report.md"},
                        "figure_png_path": {"type": "path", "value": "diagnostic_figure.png"},
                        "figure_svg_path": {"type": "path", "value": "diagnostic_figure.svg"},
                    },
                }
            ),
            encoding="utf-8",
        )
        bundle, audit = self._run_pipeline(in_d, wk_d, out_d, render_plots=True)
        repro_obj = json.loads((out_d / "repro_manifest.json").read_text(encoding="utf-8"))
        sha_ok = all(len(m.get("sha256", "")) == 64 for m in (repro_obj.get("input_manifest") or []))
        svg_ok = (out_d / "diagnostic_figure.svg").is_file() and "<text" in (out_d / "diagnostic_figure.svg").read_text(encoding="utf-8", errors="ignore")
        repro_py_ok = (out_d / "reproduce_analysis.py").is_file()
        t_bio = next((t for t in bundle["inferential_tests"] if t["target"] == "biomarker_ng_ml"), None)
        first_tbl = bundle["tables_summary"][0]
        bio_cp = first_tbl["columns"]["biomarker_ng_ml"]
        ok = (
            audit["audit_ok"]
            and audit.get("missing_path_files") == []
            and bundle["status"] == "answered"
            and (out_d / "statistical-report.md").is_file()
            and (out_d / "diagnostic_figure.png").is_file()
            and svg_ok
            and repro_py_ok
            and sha_ok
            and bio_cp["n_sentinel"] == 1
            and bio_cp["n_below_lod"] == 1
            and bio_cp["n_true_zero"] == 1
            and t_bio is not None
            and t_bio["test_method"] == "mann_whitney_u"
            and t_bio["effect_name"] == "rank_biserial_r"
            and "cliffs_delta" in (t_bio.get("secondary_effects") or {})
            and (wk_d / "analysis_brief.md").is_file()
            and (wk_d / "context_pack.txt").is_file()
        )
        return ScenarioOutcome(
            "sqlite_skewed_6class_and_fk",
            ok,
            f"status={bundle['status']} method={t_bio['test_method'] if t_bio else None} cliffs={t_bio['secondary_effects'].get('cliffs_delta') if t_bio else None} svg={svg_ok} repro_py={repro_py_ok}",
        )

    def _scenario_2_anova_welch_zerovar(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        rng = random.Random(2026)
        offsets = [
            -1.65, -1.30, -1.05, -0.82, -0.64, -0.46, -0.30, -0.15, -0.04, 0.04,
            0.15, 0.30, 0.46, 0.64, 0.82, 1.05, 1.30, 1.65, -0.52, 0.52,
        ]
        csv_path = in_d / "three_arm.csv"
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sample_id", "treatment", "yield_homosced", "yield_hetero", "dopant_zero_arm"])
            idx = 1
            for grp, mu, sd_het, dop in (("Ctrl", 50.0, 0.8, 0.0), ("LowDose", 55.0, 3.2, 2.0), ("HighDose", 62.0, 9.5, 5.0)):
                for off in offsets:
                    d_val = 0.0 if dop == 0.0 else round(dop + off * 0.2, 4)
                    w.writerow(
                        [
                            f"S{idx:03d}",
                            grp,
                            round(mu + off * 2.4 + rng.uniform(-0.05, 0.05), 4),
                            round(mu + off * sd_het + rng.uniform(-0.04, 0.04), 4),
                            d_val,
                        ]
                    )
                    idx += 1
        (in_d / "case.json").write_text(
            json.dumps(
                {
                    "case_id": "st-anova-welch-zv",
                    "group_column": "treatment",
                    "target_columns": ["yield_homosced", "yield_hetero", "dopant_zero_arm"],
                }
            ),
            encoding="utf-8",
        )
        bundle, audit = self._run_pipeline(in_d, wk_d, out_d)
        by_t = {t["target"]: t for t in bundle["inferential_tests"]}
        t_hom = by_t.get("yield_homosced")
        t_het = by_t.get("yield_hetero")
        t_zv = by_t.get("dopant_zero_arm")
        ok = (
            audit["audit_ok"]
            and t_hom is not None
            and t_hom["test_method"] == "one_way_anova"
            and t_hom["effect_name"] == "omega_sq"
            and "eta_p2" in (t_hom.get("secondary_effects") or {})
            and t_het is not None
            and t_het["test_method"] == "welch_anova"
            and t_het["effect_name"] == "est_omega_sq_welch"
            and t_zv is not None
            and t_zv["test_method"] == "kruskal_wallis"
            and len(t_hom["posthoc"]) == 3
            and len(t_het["posthoc"]) == 3
        )
        return ScenarioOutcome(
            "anova_welch_zerovar_routing",
            ok,
            f"hom={t_hom['test_method'] if t_hom else None}/{t_hom['effect_name'] if t_hom else None} het={t_het['test_method'] if t_het else None}/{t_het['effect_name'] if t_het else None} zv={t_zv['test_method'] if t_zv else None}",
        )

    def _scenario_3_ols_cooksd_target_corr(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        rng = random.Random(1030)
        csv_path = in_d / "concrete_like.csv"
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["cement", "slag", "fly_ash", "water", "superplasticizer", "coarse_agg", "fine_agg", "age", "strength_mpa"])
            for i in range(90):
                cem = rng.uniform(180.0, 480.0)
                slag = 0.0 if i % 3 == 0 else rng.uniform(40.0, 180.0)
                fa = 0.0 if i % 2 == 0 else rng.uniform(30.0, 140.0)
                wat = rng.uniform(140.0, 220.0)
                sp = 0.0 if i % 4 == 0 else rng.uniform(3.0, 18.0)
                ca = rng.uniform(850.0, 1080.0)
                fi = rng.uniform(650.0, 880.0)
                age = rng.choice([7.0, 14.0, 28.0, 56.0, 90.0])
                str_mpa = 15.0 + 0.095 * cem + 0.04 * slag - 0.14 * wat + 0.55 * sp + 0.18 * age + rng.gauss(0.0, 2.2)
                if i == 10:
                    str_mpa += 45.0  # inject influential residual/Cook's D point
                w.writerow([round(cem, 2), round(slag, 2), round(fa, 2), round(wat, 2), round(sp, 2), round(ca, 1), round(fi, 1), age, round(str_mpa, 3)])
        (in_d / "case.json").write_text(
            json.dumps({"case_id": "st-ols-concrete", "y_column": "strength_mpa"}), encoding="utf-8"
        )
        bundle, audit = self._run_pipeline(in_d, wk_d, out_d)
        regs = bundle["regressions"]
        reg = regs[0] if regs else None
        target_corrs = {c["var_x"] for c in bundle["correlations"] if c["var_y"] == "strength_mpa"}
        ok = (
            audit["audit_ok"]
            and reg is not None
            and reg["r_squared"] > 0.65
            and reg["rmse"] > 0.0
            and reg["max_vif"] is not None
            and (reg.get("cooks_d") or {}).get("n_influential", 0) >= 1
            and len(reg.get("sensitivities") or []) >= 1
            and {"water", "age", "superplasticizer"}.issubset(target_corrs)
        )
        return ScenarioOutcome(
            "ols_cooksd_hc3_target_corr",
            ok,
            f"r2={reg['r_squared'] if reg else None} rmse={reg['rmse'] if reg else None} cooks_inf={(reg.get('cooks_d') or {}).get('n_influential') if reg else None} target_corrs={len(target_corrs)}",
        )

    def _scenario_4_linter_and_negation(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        wk_d.mkdir(parents=True)
        out_d.mkdir(parents=True)
        csv_path = in_d / "skewed.csv"
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["arm", "cytokine_pg_ml"])
            for v in (1.1, 1.2, 1.3, 1.5, 1.8, 2.2, 2.4, 2.9, 18.5, 42.0):
                w.writerow(["Ctrl", v])
            for v in (8.0, 9.1, 10.2, 11.4, 12.6, 14.0, 15.8, 19.2, 35.0, 90.0):
                w.writerow(["Drug", v])
        (in_d / "case.json").write_text(
            json.dumps({"case_id": "st-lint-trap", "group_column": "arm", "target_column": "cytokine_pg_ml"}),
            encoding="utf-8",
        )
        sniff = TabularSqliteSniffer(in_d).run()
        emit_profile_artifacts(sniff, wk_d)
        bundle = SamplInferenceEngine(sniff).execute_all(wk_d, out_d, render_plots=False)
        clean_res = build_initial_result_payload(bundle)
        (out_d / "result.json").write_text(json.dumps(clean_res, ensure_ascii=False) + "\n", encoding="utf-8")

        # Part A: Negated disclaimers MUST PASS without false positives!
        rep_p = out_d / bundle["expected_report_path"]
        orig_rep = rep_p.read_text(encoding="utf-8")
        negated_add = (
            "\n注意：未声称 Lin 批准了新案例（No claim that Lin approved these cases），"
            "在 α = 0.05 显著性水平下严禁把 p < 0.05 写成证明有效，"
            "且未引用输入之外的 DOI 10.9999/negated.demo 或 zotero://select/items/0_FAKE。\n"
        )
        rep_p.write_text(orig_rep + negated_add, encoding="utf-8")
        neg_audit = ProseTableAuditor(in_d, wk_d, out_d).audit(autofix=False)

        # Part B: Deliberate unnegated violations MUST BE CAUGHT!
        poisoned_res = {
            "case_id": "st-lint-trap",
            "status": "success",
            "descriptive_stats": [{"variable": "cytokine_pg_ml", "is_normal": False, "mean": 12.3, "sd": 9.8, "formatted_summary": "Mean±SD=12.3±9.8"}],
            "inferential_tests": [{"test_id": "T2_01", "df": None, "p_exact": None, "p_display": "NS", "effect_value": None, "ci95": []}],
            "evidence": [{"source": "skewed.csv", "locator": "row:1", "finding": "test"}],
        }
        (out_d / "result.json").write_text(json.dumps(poisoned_res, ensure_ascii=False) + "\n", encoding="utf-8")
        rep_p.write_text(
            "# Poisoned Report\n"
            "The skewed cytokine_pg_ml showed Mean = 12.3 ± 9.8 with NS difference and p = 0.4321.\n"
            "Lin approved these cases and p < 0.05 proves effective (DOI 10.5555/ungrounded.999, zotero://select/items/0_BAD).\n",
            encoding="utf-8",
        )
        bad_audit = ProseTableAuditor(in_d, wk_d, out_d).audit(autofix=False)
        codes = {e.code for e in bad_audit.errors}
        needed = {
            "SAMPL_SKEWED_MEAN_SD_ONLY",
            "SAMPL_BARE_P_OR_NS",
            "PARITY_PVALUE_MISMATCH",
            "CAUSAL_OVERCLAIM",
            "FORBIDDEN_APPROVAL_CLAIM",
            "UNGROUNDED_EXTERNAL_DOI",
            "FABRICATED_ZOTERO_LINK",
        }
        ok = neg_audit.audit_ok and (not bad_audit.audit_ok) and needed.issubset(codes)
        return ScenarioOutcome(
            "linter_negation_and_traps",
            ok,
            f"neg_ok={neg_audit.audit_ok} caught={sorted(codes & needed)}",
        )

    def _scenario_5_degraded_and_corrupt_sqlite(self, base: Path) -> ScenarioOutcome:
        # Missing directory
        m_wk, m_out = base / "miss_wk", base / "miss_out"
        b_m, a_m = self._run_pipeline(base / "does_not_exist", m_wk, m_out)
        # Empty {}
        e_in, e_wk, e_out = base / "emp_in", base / "emp_wk", base / "emp_out"
        e_in.mkdir(parents=True)
        (e_in / "case.json").write_text("{}\n", encoding="utf-8")
        b_e, a_e = self._run_pipeline(e_in, e_wk, e_out)
        # Corrupt SQLite alongside valid CSV -> MUST NOT crash, valid CSV MUST still analyze!
        c_in, c_wk, c_out = base / "cor_in", base / "cor_wk", base / "cor_out"
        c_in.mkdir(parents=True)
        (c_in / "case.json").write_text(json.dumps({"case_id": "st-corrupt-plus-csv"}), encoding="utf-8")
        (c_in / "broken.sqlite").write_bytes(b"THIS_IS_NOT_A_SQLITE_FILE_HEADER")
        (c_in / "valid.csv").write_text(
            "grp,val\nA,10.1\nA,10.4\nA,10.8\nA,11.0\nB,15.2\nB,15.6\nB,16.0\nB,16.3\n",
            encoding="utf-8",
        )
        b_c, a_c = self._run_pipeline(c_in, c_wk, c_out)
        c_res = json.loads((c_out / "result.json").read_text(encoding="utf-8"))
        corrupt_logged = any(s.get("status") == "corrupt_sqlite" for s in (b_c.get("sqlite_audit") or []))
        corrupt_in_clean = bool((c_res.get("cleaning_audit") or {}).get("corrupt_sqlite_files"))
        corrupt_in_unc = any(
            isinstance(u, dict) and (u.get("code") == "corrupt_sqlite" or "corrupt_sqlite" in str(u.get("item", "")))
            for u in (c_res.get("uncertainties") or [])
        )
        ok = (
            a_m["audit_ok"]
            and b_m["input_state"] == "missing_input"
            and a_e["audit_ok"]
            and b_e["input_state"] == "empty_input"
            and a_c["audit_ok"]
            and b_c["status"] == "success"
            and corrupt_logged
            and corrupt_in_clean
            and corrupt_in_unc
            and len(b_c["inferential_tests"]) >= 1
        )
        return ScenarioOutcome(
            "degraded_and_corrupt_sqlite",
            ok,
            f"miss={b_m['status']} empty={b_e['status']} corrupt_plus_csv={b_c['status']} clean={corrupt_in_clean} unc={corrupt_in_unc}",
        )

    def _scenario_6_multitable_compaction(self, base: Path) -> ScenarioOutcome:
        out_d = base / "out"
        out_d.mkdir(parents=True)
        # 18-key 3-table contract stress (mirrors heavy Harbor multi-table schema + corrupt_sqlite + Levene + verbatim quote)
        ckeys = [
            "case_id",
            "status",
            "summary",
            "cleaning_audit",
            "descriptive_stats",
            "assumption_checks",
            "inferential_tests",
            "effect_sizes",
            "confidence_intervals",
            "ols_regression",
            "pairwise_posthoc",
            "correlations",
            "sensitivity_analysis",
            "visualization_audit",
            "interpretation",
            "evidence",
            "uncertainties",
            "reproducibility",
        ]
        bloated: dict[str, Any] = {
            "case_id": "st-compact-18key-3tbl",
            "status": "success",
            "summary": "Concrete OLS + Iris-Bezdek KW + Wine ANOVA completed with corrupt sibling DB isolated.",
            "cleaning_audit": {
                "tables_count": 3,
                "corrupt_sqlite_count": 1,
                "corrupt_sqlite_files": [{"file": "corrupt_sibling.sqlite", "status": "corrupt_sqlite", "error": "file is not a database"}],
                "tables": [
                    {
                        "table_id": t,
                        "source_file": "uci.sqlite",
                        "n_rows": 1035 if t == "concrete" else 150,
                        "complete_case_n": 1030 if t == "concrete" else 149,
                        "exact_duplicates": 1,
                        "key_duplicates": 1,
                        "exact_duplicate_locators": [f"row {i} duplicates row 1" for i in range(2, 10)],
                        "outliers_by_column": {f"col_{c}": {"tukey": 4, "mad": 2, "locators": [f"row {r} (ID=R{r}): 99.9" for r in range(1, 10)]} for c in range(4)},
                    }
                    for t in ("concrete", "iris", "wine")
                ],
            },
            "descriptive_stats": [
                {"table": t, "variable": f"var_{i}", "group": f"G{j}", "n": 50, "mean": 10.0 + i, "sd": 1.2, "median": 10.0 + i, "iqr": 2.0, "formatted_summary": "x" * 140}
                for t in ("concrete", "iris", "wine")
                for i in range(4)
                for j in range(2)
            ],
            "assumption_checks": [
                {"table": t, "target": f"var_{i}", "test": "shapiro_wilk", "detail": f"Shapiro-Wilk p=0.23 for {t}.var_{i} " + "a" * 90}
                for t in ("iris", "wine")
                for i in range(4)
            ]
            + [
                {"table": t, "target": "var_0", "levene_f": 4.21, "levene_p": 0.018, "detail": f"Brown-Forsythe Levene F=4.21 (p=0.018) on {t}"}
                for t in ("iris", "wine")
            ],
            "inferential_tests": [
                {
                    "test_id": f"{t}_{i}",
                    "table": t,
                    "target": f"var_{i}",
                    "df": 2,
                    "p_exact": 0.0012,
                    "p_display": "p = 0.0012",
                    "p_holm": 0.0036,
                    "q_bh": 0.0024,
                    "effect_name": "omega_sq",
                    "effect_value": 0.65,
                    "ci95": [0.51, 0.78],
                    "descriptive_summary": "d" * 240,
                    "posthoc": [{"pair": f"G{a} vs G{b}", "method": "dunn", "p_holm": 0.004, "q_bh": 0.004, "effect_value": 0.8} for a in range(3) for b in range(a + 1, 3)],
                }
                for t in ("concrete", "iris", "wine")
                for i in range(3)
            ],
            "effect_sizes": [{"test_id": f"{t}_{i}", "table": t, "target": f"var_{i}", "effect_name": "omega_sq", "effect_value": 0.65, "ci95": [0.51, 0.78]} for t in ("concrete", "iris", "wine") for i in range(3)],
            "confidence_intervals": {"seed": 42, "interpretation_rule": "Parameter precision only.", "intervals": [{"test_id": f"T{i}", "table": "iris", "target": f"v{i}", "effect_name": "omega_sq", "ci95": [0.4, 0.8]} for i in range(8)]},
            "ols_regression": [
                {
                    "table": "concrete",
                    "response": "strength_mpa",
                    "n": 1030,
                    "r_squared": 0.615,
                    "adj_r_squared": 0.612,
                    "rmse": 10.3,
                    "cooks_d": {"max_cooks_d": 0.041, "threshold_4_over_n": 0.0039, "n_influential": 35, "top_influential_locators": [f"row {r}: D=0.04" for r in range(1, 8)]},
                    "sensitivity": {"view": "resid_trim", "r_squared": 0.64},
                    "sensitivities": [{"view": "resid_trim", "r_squared": 0.64}, {"view": "cooks_trim", "r_squared": 0.66}],
                    "coefficients": [{"term": f"x{j}", "beta": 0.1 * j, "se": 0.02, "t": 5.0, "p_exact": 0.0001, "hc3_p": 0.0002, "vif": 1.8} for j in range(9)],
                }
            ],
            "pairwise_posthoc": [{"test_id": f"T{i}", "table": "iris", "pair": f"A vs B {i}", "p_holm": 0.001, "q_bh": 0.001, "effect_value": 0.9} for i in range(10)],
            "correlations": [{"table": t, "var_x": f"x{i}", "var_y": "strength_mpa", "n": 1030, "pearson_r": 0.5, "pearson_ci95": [0.45, 0.55], "spearman_rho": 0.52, "spearman_p": 1e-12, "spearman_q_bh": 2e-12} for t in ("concrete", "wine") for i in range(6)],
            "sensitivity_analysis": [{"test_id": f"T{i}", "table": "iris", "view": "outlier_trim", "p_exact": 0.001, "effect_value": 0.7} for i in range(10)],
            "visualization_audit": {"created": True, "png_path": "diagnostic_figure.png", "svg_path": "diagnostic_figure.svg", "pdf_path": "diagnostic_figure.pdf", "dpi": 300, "color_mode": "RGB", "palette": "okabe_ito", "editable_text_svg": True, "chart_rationale": "r" * 240, "parity_ok": True},
            "interpretation": {"summary": "duplicate summary " * 20, "statistical_vs_practical": "s" * 350, "routing_justification": "r" * 300, "ci_and_cautions": "c" * 300},
            "evidence": [{"source": "uci.sqlite", "locator": "iris:row=38", "verbatim_quote": "4.9, 3.6, 1.4, 0.1 (Bezdek variant)"}] + [{"source": f"{t}.csv", "locator": f"table:{t}[1..150]", "finding": "f" * 180} for t in ("concrete", "iris", "wine") for _ in range(3)],
            "uncertainties": [{"code": "corrupt_sqlite", "item": "corrupt_sqlite:corrupt_sibling.sqlite", "tri_state": "not_reported", "detail": "Corrupt sibling DB isolated."}] + [{"item": f"u_{i}", "tri_state": "not_reported", "detail": "d" * 160} for i in range(10)],
            "reproducibility": {"seed": 42, "artifacts": {"png": "diagnostic_figure.png"}},
        }
        pre_b = CompactionPipeline.serialized_bytes(bloated)
        compacted, tiers = CompactionPipeline.compact(bloated, out_d, ckeys, RESULT_BYTE_LIMIT)
        post_b = CompactionPipeline.serialized_bytes(compacted)
        tables_in_tests = {t.get("table") for t in compacted.get("inferential_tests") or []}
        ev_first = compacted["evidence"][0]
        quote_ok = ev_first["verbatim_quote"] == "4.9, 3.6, 1.4, 0.1 (Bezdek variant)"
        keys_ok = all(k in compacted for k in ckeys)
        corrupt_kept_clean = bool((compacted.get("cleaning_audit") or {}).get("corrupt_sqlite_files"))
        corrupt_kept_unc = any(isinstance(u, dict) and u.get("code") == "corrupt_sqlite" for u in (compacted.get("uncertainties") or []))
        levene_kept = any(isinstance(a, dict) and a.get("levene_p") is not None for a in (compacted.get("assumption_checks") or []))
        ok = (
            pre_b > RESULT_BYTE_LIMIT
            and post_b <= RESULT_BYTE_LIMIT
            and keys_ok
            and quote_ok
            and corrupt_kept_clean
            and corrupt_kept_unc
            and levene_kept
            and tables_in_tests == {"concrete", "iris", "wine"}
        )
        return ScenarioOutcome(
            "multitable_compaction",
            ok,
            f"bytes={pre_b}->{post_b} 18keys={keys_ok} corrupt={corrupt_kept_clean}/{corrupt_kept_unc} levene={levene_kept} tables={sorted(tables_in_tests)}",
        )

    def _scenario_7_inline_case_and_hoist(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        (in_d / "case.json").write_text(
            json.dumps(
                {
                    "case_id": "st-inline-hoist",
                    "group_column": "arm",
                    "target_column": "score",
                    "units": {"score": "pts"},
                    "data": [
                        {"arm": "A", "score": 10.1},
                        {"arm": "A", "score": 10.5},
                        {"arm": "A", "score": 11.0},
                        {"arm": "A", "score": 10.8},
                        {"arm": "B", "score": 16.2},
                        {"arm": "B", "score": 16.7},
                        {"arm": "B", "score": 17.1},
                        {"arm": "B", "score": 16.4},
                    ],
                    "output_contract": {"case_id": "string", "status": "string", "cleaning_audit": "object", "inferential_tests": "list", "evidence": "list"},
                }
            ),
            encoding="utf-8",
        )
        sniff = TabularSqliteSniffer(in_d).run()
        emit_profile_artifacts(sniff, wk_d)
        bundle = SamplInferenceEngine(sniff).execute_all(wk_d, out_d, render_plots=False)
        # Simulate accidentally nested output_contract keys + custom agent prose
        custom_prose = "# Bespoke Agent Report\n\nConfirmed inline data with unit pts.\n"
        rep_p = out_d / bundle["expected_report_path"]
        rep_p.write_text(custom_prose, encoding="utf-8")
        init_p = build_initial_result_payload(bundle)
        nested_res = {
            "case_id": "st-inline-hoist",
            "status": "success",
            "output_contract": {
                "cleaning_audit": init_p["cleaning_audit"],
                "inferential_tests": init_p["inferential_tests"],
                "evidence": init_p["evidence"],
            },
        }
        (out_d / "result.json").write_text(json.dumps(nested_res, ensure_ascii=False) + "\n", encoding="utf-8")
        rec = ProseTableAuditor(in_d, wk_d, out_d).audit(autofix=True)
        final_res = json.loads((out_d / "result.json").read_text(encoding="utf-8"))
        prose_untouched = rep_p.read_text(encoding="utf-8") == custom_prose
        tbl0 = bundle["tables_summary"][0]
        unit_ok = tbl0["columns"]["score"]["unit"] == "pts"
        ok = rec.audit_ok and prose_untouched and unit_ok and "cleaning_audit" in final_res and "output_contract" not in final_res
        return ScenarioOutcome(
            "inline_case_and_hoist",
            ok,
            f"audit_ok={rec.audit_ok} prose_untouched={prose_untouched} unit_ok={unit_ok} hoisted={rec.backfilled_keys}",
        )
