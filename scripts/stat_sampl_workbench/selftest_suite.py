# -*- coding: utf-8 -*-
"""Six-scenario adversarial clean-room self-test suite for stat_sampl_workbench."""
from __future__ import annotations

import csv
import json
import math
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
    """Executes all 6 adversarial verification scenarios inside an isolated temp sandbox."""

    def run_all(self) -> dict[str, Any]:
        outcomes: list[ScenarioOutcome] = []
        with tempfile.TemporaryDirectory(prefix="sampl_wb_selftest_") as tmp_root:
            root = Path(tmp_root)
            outcomes.append(self._scenario_1_sqlite_skewed(root / "s1_sqlite"))
            outcomes.append(self._scenario_2_symmetric_anova(root / "s2_anova"))
            outcomes.append(self._scenario_3_continuous_ols(root / "s3_ols"))
            outcomes.append(self._scenario_4_linter_and_parity(root / "s4_lint"))
            outcomes.append(self._scenario_5_missing_and_empty(root / "s5_degraded"))
            outcomes.append(self._scenario_6_lossless_compaction(root / "s6_compact"))

        all_ok = all(o.passed for o in outcomes)
        return {
            "stage": "selftest",
            "ok": all_ok,
            "passed": sum(1 for o in outcomes if o.passed),
            "total": len(outcomes),
            "scenarios": [{"name": o.name, "ok": o.passed, "detail": o.detail} for o in outcomes],
        }

    def _run_pipeline(self, in_dir: Path, work_dir: Path, out_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
        sniff = TabularSqliteSniffer(in_dir).run()
        emit_profile_artifacts(sniff, work_dir)
        engine = SamplInferenceEngine(sniff)
        bundle = engine.execute_all(work_dir, out_dir)
        init_res = build_initial_result_payload(bundle)
        (out_dir / "result.json").write_text(
            json.dumps(init_res, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8"
        )
        auditor = ProseTableAuditor(in_dir, work_dir, out_dir)
        receipt = auditor.audit(autofix=True)
        return bundle, receipt.to_compact_dict()

    def _scenario_1_sqlite_skewed(self, base: Path) -> ScenarioOutcome:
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
        # Right-skewed lognormal-like values + SQL NULL + empty + <LOD + true zero + TEXT numeric + outlier + exact duplicate
        veh = [1.2, 1.4, 1.5, 1.7, 1.9, 2.0, 2.1, 2.3, 2.5, 2.8, 3.1, 3.4, 4.9, 8.8, 38.5, 0.0]
        trt = [5.1, 5.4, 5.8, 6.2, 6.5, 7.0, 7.3, 7.9, 8.5, 9.2, 10.4, 12.1, 15.6, 22.0, 68.0, 82.0]
        rows: list[tuple[Any, ...]] = []
        sid = 100
        for idx, v in enumerate(veh):
            sid += 1
            val = str(v) if idx == 2 else v  # inject TEXT-stored numeric value
            rows.append((sid, 1, val, round(10.0 + idx * 0.4, 2)))
        for idx, v in enumerate(trt):
            sid += 1
            rows.append((sid, 2, v, round(16.0 + idx * 0.5, 2)))
        rows.append((101, 1, 1.2, 10.0))  # exact duplicate of first row
        rows.append((990, 1, None, 11.1))  # SQL NULL
        rows.append((991, 2, "", 12.2))  # empty string
        rows.append((992, 2, "<LOD", 13.3))  # left-censored <LOD
        conn.executemany("INSERT INTO assay_reads VALUES (?, ?, ?, ?)", rows)
        conn.commit()
        conn.close()

        (in_d / "case.json").write_text(
            json.dumps(
                {
                    "case_id": "st-sqlite-skewed",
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
        bundle, audit = self._run_pipeline(in_d, wk_d, out_d)
        res_obj = json.loads((out_d / "result.json").read_text(encoding="utf-8"))
        repro_obj = json.loads((out_d / "repro_manifest.json").read_text(encoding="utf-8"))
        sha_ok = all(len(m.get("sha256", "")) == 64 for m in (repro_obj.get("input_manifest") or []))
        svg_ok = (out_d / "diagnostic_figure.svg").is_file() and "<text" in (out_d / "diagnostic_figure.svg").read_text(encoding="utf-8", errors="ignore")
        t_bio = next((t for t in bundle["inferential_tests"] if t["target"] == "biomarker_ng_ml"), None)
        sql_rep = bundle["sqlite_audit"][0] if bundle["sqlite_audit"] else {}
        ok = (
            audit["audit_ok"]
            and audit.get("missing_path_files") == []
            and bundle["status"] == "answered"
            and isinstance(res_obj.get("visualization_audit"), dict)
            and res_obj.get("report_path") == "statistical-report.md"
            and res_obj.get("figure_png_path") == "diagnostic_figure.png"
            and res_obj.get("figure_svg_path") == "diagnostic_figure.svg"
            and (out_d / "statistical-report.md").is_file()
            and (out_d / "diagnostic_figure.png").is_file()
            and svg_ok
            and sha_ok
            and t_bio is not None
            and t_bio["test_method"] == "mann_whitney_u"
            and t_bio["effect_name"] == "rank_biserial_r"
            and t_bio["q_bh"] is not None
            and t_bio["p_holm"] is not None
            and "biomarker_ng_ml" in bundle["skewed_variables"]
            and "assay_reads" in (sql_rep.get("joined_tables") or [])
            and len(t_bio["sensitivities"]) >= 2
        )
        return ScenarioOutcome(
            "sqlite_skewed_routing",
            ok,
            f"status={bundle['status']} method={t_bio['test_method'] if t_bio else None} svg={svg_ok} sha64={sha_ok} sens={len(t_bio['sensitivities']) if t_bio else 0}",
        )

    def _scenario_2_symmetric_anova(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        rng = random.Random(2026)
        # Symmetric normal-like 3-group data with equal SD
        offsets = [
            -1.65, -1.30, -1.05, -0.82, -0.64, -0.46, -0.30, -0.15, -0.04, 0.04,
            0.15, 0.30, 0.46, 0.64, 0.82, 1.05, 1.30, 1.65, -0.52, 0.52,
        ]
        csv_path = in_d / "three_arm.csv"
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sample_id", "treatment", "yield_mg"])
            idx = 1
            for grp, mu in (("Ctrl", 50.0), ("LowDose", 55.0), ("HighDose", 62.0)):
                for off in offsets:
                    w.writerow([f"S{idx:03d}", grp, round(mu + off * 2.4 + rng.uniform(-0.08, 0.08), 4)])
                    idx += 1
        (in_d / "case.json").write_text(
            json.dumps({"case_id": "st-anova-3grp", "group_column": "treatment", "target_column": "yield_mg"}),
            encoding="utf-8",
        )
        bundle, audit = self._run_pipeline(in_d, wk_d, out_d)
        t0 = bundle["inferential_tests"][0] if bundle["inferential_tests"] else None
        ok = (
            audit["audit_ok"]
            and t0 is not None
            and t0["test_method"] == "one_way_anova"
            and t0["df"] == [2, 57]
            and t0["effect_name"] == "eta_p2"
            and len(t0["posthoc"]) == 3
            and all(p.get("p_holm") is not None and p.get("q_bh") is not None for p in t0["posthoc"])
            and any(s["method"] == "kruskal_wallis" for s in t0["sensitivities"])
        )
        return ScenarioOutcome(
            "symmetric_3group_anova",
            ok,
            f"method={t0['test_method'] if t0 else None} df={t0['df'] if t0 else None} posthoc={len(t0['posthoc']) if t0 else 0}",
        )

    def _scenario_3_continuous_ols(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        rng = random.Random(1030)
        csv_path = in_d / "concrete_like.csv"
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["cement_kg_m3", "water_kg_m3", "age_days", "strength_mpa"])
            for _ in range(75):
                cem = rng.uniform(180.0, 480.0)
                wat = rng.uniform(140.0, 220.0)
                age = rng.choice([7.0, 14.0, 28.0, 56.0, 90.0])
                str_mpa = 15.0 + 0.095 * cem - 0.14 * wat + 0.18 * age + rng.gauss(0.0, 2.5)
                w.writerow([round(cem, 2), round(wat, 2), age, round(str_mpa, 3)])
        (in_d / "case.json").write_text(
            json.dumps({"case_id": "st-ols-continuous", "y_column": "strength_mpa"}), encoding="utf-8"
        )
        bundle, audit = self._run_pipeline(in_d, wk_d, out_d)
        reg = bundle["regressions"][0] if bundle["regressions"] else None
        ok = (
            audit["audit_ok"]
            and reg is not None
            and reg["r_squared"] > 0.70
            and reg["max_vif"] is not None
            and len(bundle["correlations"]) >= 3
            and len(bundle["inferential_tests"]) == 0
        )
        return ScenarioOutcome(
            "continuous_ols_diagnostics",
            ok,
            f"r2={reg['r_squared'] if reg else None} max_vif={reg['max_vif'] if reg else None} cors={len(bundle['correlations'])}",
        )

    def _scenario_4_linter_and_parity(self, base: Path) -> ScenarioOutcome:
        in_d, wk_d, out_d = base / "in", base / "work", base / "out"
        in_d.mkdir(parents=True)
        wk_d.mkdir(parents=True)
        out_d.mkdir(parents=True)
        # Seed a real computed bundle from scenario 1 logic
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
        bundle = SamplInferenceEngine(sniff).execute_all(wk_d, out_d)

        # Deliberately poison result.json and analysis_report.md with 4 SAMPL + parity violations
        poisoned_res = {
            "case_id": "st-lint-trap",
            "status": "success",
            "descriptive_stats": [
                {"variable": "cytokine_pg_ml", "is_normal": False, "mean": 12.3, "sd": 9.8, "formatted_summary": "Mean±SD=12.3±9.8"}
            ],
            "inferential_tests": [
                {"test_id": "T2_01", "estimable": True, "test_method": "mann_whitney_u", "p_exact": None, "p_display": "NS", "df": None, "effect_value": None, "ci95": None}
            ],
            "evidence": [{"source": "skewed.csv", "locator": "rows:1..20", "finding": "synthetic"}],
        }
        (out_d / "result.json").write_text(json.dumps(poisoned_res), encoding="utf-8")
        (out_d / "analysis_report.md").write_text(
            "# Report\n"
            "For cytokine_pg_ml, Mean = 12.3 ± 9.8.\n"
            "The primary comparison was NS and subgroup showed p < 0.05.\n"
            "Re-analysis yielded exact p = 0.4123 with n = 999.\n",
            encoding="utf-8",
        )
        receipt = ProseTableAuditor(in_d, wk_d, out_d).audit(autofix=False)
        codes = {e.code for e in receipt.errors}
        required_hits = {
            "SAMPL_SKEWED_MEAN_SD_ONLY",
            "SAMPL_BARE_P_OR_NS",
            "SAMPL_MISSING_DF",
            "SAMPL_MISSING_EFFECT_SIZE",
            "SAMPL_MISSING_OR_INVALID_CI95",
            "PARITY_PVALUE_MISMATCH",
            "PARITY_SAMPLE_SIZE_MISMATCH",
        }
        ok = (not receipt.audit_ok) and required_hits.issubset(codes)
        return ScenarioOutcome("sampl_linter_and_parity_trap", ok, f"caught={sorted(codes)}")

    def _scenario_5_missing_and_empty(self, base: Path) -> ScenarioOutcome:
        # 5a: missing input directory
        wk1, out1 = base / "m_work", base / "m_out"
        b1, a1 = self._run_pipeline(base / "does_not_exist", wk1, out1)
        # 5b: empty {} case.json
        in2, wk2, out2 = base / "e_in", base / "e_work", base / "e_out"
        in2.mkdir(parents=True)
        (in2 / "case.json").write_text("{}\n", encoding="utf-8")
        b2, a2 = self._run_pipeline(in2, wk2, out2)
        ok = (
            b1["input_state"] == "missing_input"
            and (out1 / "result.json").is_file()
            and a1["audit_ok"]
            and b2["input_state"] == "empty_input"
            and (out2 / "result.json").is_file()
            and a2["audit_ok"]
        )
        return ScenarioOutcome("missing_and_empty_graceful", ok, f"missing={b1['status']} empty={b2['status']}")

    def _scenario_6_lossless_compaction(self, base: Path) -> ScenarioOutcome:
        out_d = base / "out"
        out_d.mkdir(parents=True)
        contract_keys = ["case_id", "status", "evidence", "verdict", "interpretation", "inferential_tests", "reproducibility"]
        oversized = {
            "case_id": "st-compact-35kb",
            "status": "answered",
            "verdict": "Primary Kruskal-Wallis H=18.42 (df=2, p=9.98e-05, epsilon_sq=0.39) remains stable after outlier trimming.",
            "evidence": [
                {
                    "source": "alloy_fatigue_cycles.csv",
                    "locator": f"row:{i}",
                    "verbatim_quote": f"Sample A{i:02d} HIP cycle life = {210 + i} kcycles",
                    "tri_state": "reported",
                }
                for i in range(1, 7)
            ],
            "interpretation": {
                "summary": "Core statistical summary preserved verbatim.",
                "verbose_background": "Detailed domain narrative context. " * 220,
                "secondary_appendix": "Extended methodology notes. " * 220,
            },
            "inferential_tests": [
                {
                    "test_id": f"T_{i:02d}",
                    "estimable": True,
                    "test_method": "kruskal_wallis",
                    "statistic": 18.423456789123,
                    "df": 2,
                    "p_exact": 0.000099812345,
                    "p_holm": 0.0002994,
                    "q_bh": 0.0001996,
                    "effect_name": "epsilon_sq",
                    "effect_value": 0.39123456,
                    "ci95": [0.1823456, 0.5912345],
                    "notes": "Repeated method note " * 40,
                }
                for i in range(1, 22)
            ],
            "reproducibility": {"seed": 42, "artifacts": {"table": "statistical_results_table.csv"}},
        }
        pre_bytes = CompactionPipeline.serialized_bytes(oversized)
        compacted, tiers = CompactionPipeline.compact(oversized, out_d, contract_keys, RESULT_BYTE_LIMIT)
        post_bytes = CompactionPipeline.serialized_bytes(compacted)
        ok = (
            pre_bytes > 35000
            and post_bytes <= RESULT_BYTE_LIMIT
            and all(k in compacted for k in contract_keys)
            and compacted["verdict"] == oversized["verdict"]
            and len(compacted["evidence"]) == len(oversized["evidence"])
            and all(ev["verbatim_quote"] == orig["verbatim_quote"] for ev, orig in zip(compacted["evidence"], oversized["evidence"]))
        )
        return ScenarioOutcome(
            "lossless_compaction_35kb",
            ok,
            f"pre={pre_bytes}B -> post={post_bytes}B tiers={len(tiers)}",
        )
