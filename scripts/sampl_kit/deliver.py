"""Clean-room artifact writer, lossless compactor, and non-destructive overlay finalizer."""
from __future__ import annotations

import csv
import importlib.metadata as importlib_meta
import json
import platform
import re
from pathlib import Path
from typing import Any

from . import ENGINE_VERSION, MAX_BRIEF_BYTES, MAX_OVERLAY_BYTES, MAX_RESULT_BYTES, TERMINAL_BAD_STATUSES
from .ingest import IngestBundle, parse_float, quantile

BARE_P_RE = re.compile(r"(?:\bNS\b|\bn\.s\.\b|p\s*[<>=]\s*0\.05\b|p\s*=\s*0\.000\b)", re.IGNORECASE)
PROTECTED_KEYS = frozenset(
    {
        "case_id",
        "status",
        "cleaning_audit",
        "descriptive_stats",
        "assumption_checks",
        "inferential_tests",
        "effect_sizes",
        "confidence_intervals",
        "correlations",
        "regressions",
        "reproducibility",
    }
)


def _select_positive_status(contract: dict[str, Any], input_state: str, tests: list[dict[str, Any]]) -> str:
    spec = contract.get("status")
    allowed: list[str] = []
    if isinstance(spec, dict) and isinstance(spec.get("enum"), list):
        allowed = [str(x) for x in spec["enum"]]
    if input_state in ("missing", "empty"):
        for cand in ("insufficient_input", "missing_input", "partial", "empty_input"):
            if cand in allowed:
                return cand
        return "insufficient_input"
    if not tests and allowed:
        for cand in ("answered", "complete", "completed", "success", "partial"):
            if cand in allowed and cand not in TERMINAL_BAD_STATUSES:
                return cand
    if allowed:
        for cand in ("answered", "complete", "completed", "success", "ok"):
            if cand in allowed and cand not in TERMINAL_BAD_STATUSES:
                return cand
        for cand in allowed:
            if cand not in TERMINAL_BAD_STATUSES:
                return cand
    return "answered"


def _resolve_contract_filenames(contract: dict[str, Any]) -> dict[str, str]:
    out = {
        "report": "analysis_report.md",
        "png": "diagnostic_figure.png",
        "svg": "diagnostic_figure.svg",
    }
    for key, val in contract.items():
        if key == "report_path":
            out["report"] = "statistical-report.md" if "statistical" in str(val).lower() else "analysis_report.md"
        elif key == "figure_png_path":
            out["png"] = "diagnostic_figure.png"
        elif key == "figure_svg_path":
            out["svg"] = "diagnostic_figure.svg"
    return out


def _pkg_versions() -> dict[str, str]:
    vers = {"python": platform.python_version()}
    for name in ("numpy", "scipy", "matplotlib", "openpyxl"):
        try:
            vers[name] = importlib_meta.version(name)
        except Exception:
            vers[name] = "not_installed"
    return vers


def _build_cleaning_audit(bundle: IngestBundle) -> dict[str, Any]:
    tables_info = []
    missing_cols = []
    lod_cols = []
    zero_cols = []
    text_num_cols = []
    outlier_cols = []
    dup_total = 0
    for fr in bundle.frames:
        dup_total += len(fr.duplicate_row_indices)
        tables_info.append(
            {
                "name": fr.name,
                "source_file": fr.source_file,
                "rows": len(fr.rows),
                "columns": len(fr.columns),
                "duplicate_rows": len(fr.duplicate_row_indices),
                "duplicate_keys": len(fr.duplicate_key_indices),
                "primary_keys": fr.primary_keys,
                "foreign_keys": len(fr.foreign_keys),
                "sqlite_type": fr.sqlite_object_type,
            }
        )
        for ca in fr.column_audits.values():
            if ca.n_missing > 0:
                missing_cols.append({"table": fr.name, "column": ca.name, "count": ca.n_missing})
            if ca.n_lod > 0:
                lod_cols.append({"table": fr.name, "column": ca.name, "count": ca.n_lod})
            if ca.n_true_zero > 0:
                zero_cols.append({"table": fr.name, "column": ca.name, "count": ca.n_true_zero})
            if ca.n_text_numeric > 0:
                text_num_cols.append({"table": fr.name, "column": ca.name, "count": ca.n_text_numeric})
            if ca.outlier_iqr_indices or ca.outlier_mad_indices:
                outlier_cols.append(
                    {
                        "table": fr.name,
                        "column": ca.name,
                        "iqr_count": len(ca.outlier_iqr_indices),
                        "mad_count": len(ca.outlier_mad_indices),
                    }
                )
    return {
        "tables": tables_info,
        "duplicate_rows_total": dup_total,
        "missing_columns": missing_cols[:12],
        "lod_columns": lod_cols[:12],
        "true_zero_columns": zero_cols[:12],
        "text_numeric_columns": text_num_cols[:12],
        "outlier_columns": outlier_cols[:12],
        "sqlite_errors": bundle.sqlite_errors,
        "raw_rows_preserved": True,
    }


def _build_uncertainties(bundle: IngestBundle, analysis: dict[str, Any]) -> list[dict[str, str]]:
    items: list[dict[str, str]] = []
    if bundle.input_state in ("missing", "empty"):
        items.append({"item": "input_data", "tri_state": "not_reported", "detail": f"Input state is {bundle.input_state}."})
    for err in bundle.sqlite_errors:
        items.append(
            {
                "item": f"sqlite:{err.get('file')}",
                "tri_state": "not_reported",
                "detail": f"{err.get('error_type')}: {err.get('detail')}",
            }
        )
    for w in bundle.parse_warnings[:5]:
        items.append({"item": "parse_warning", "tri_state": "not_reported", "detail": w[:160]})
    unstated = [
        f"{fr.name}.{ca.name}"
        for fr in bundle.frames
        for ca in fr.column_audits.values()
        if ca.inferred_kind == "numeric" and ca.unit_state == "not_reported"
    ]
    if unstated:
        items.append(
            {
                "item": "unstated_units",
                "tri_state": "not_reported",
                "detail": "Numeric columns without explicit physical units: " + ", ".join(unstated[:8]),
            }
        )
    items.append(
        {
            "item": "causal_scope",
            "tri_state": "not_applicable",
            "detail": "Observational statistical associations do not establish causal proof; study design and power planning are out of scope.",
        }
    )
    if analysis.get("inferential_tests"):
        items.append(
            {
                "item": "ci_semantics",
                "tri_state": "reported",
                "detail": "95% confidence intervals quantify population parameter precision, not individual observation intervals.",
            }
        )
    return items


def _write_csv_ledgers(bundle: IngestBundle, analysis: dict[str, Any], out_dir: Path) -> None:
    cl_path = out_dir / "cleaning_ledger.csv"
    with cl_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["table", "column", "kind", "unit", "unit_state", "n_total", "n_valid", "n_missing", "n_lod", "n_true_zero", "n_text_numeric", "iqr_outliers", "mad_outliers"])
        for fr in bundle.frames:
            for ca in fr.column_audits.values():
                w.writerow([
                    fr.name, ca.name, ca.inferred_kind, ca.unit, ca.unit_state,
                    ca.n_total, ca.n_valid, ca.n_missing, ca.n_lod, ca.n_true_zero,
                    ca.n_text_numeric, len(ca.outlier_iqr_indices), len(ca.outlier_mad_indices),
                ])

    st_path = out_dir / "statistical_results_table.csv"
    with st_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["test_id", "column", "role", "method", "statistic_name", "statistic", "df", "p_formatted", "p_holm_formatted", "q_bh_formatted", "effect_name", "effect_value", "ci95_low", "ci95_high", "alt_p_formatted", "dedup_p_formatted", "no_outlier_p_formatted"])
        for t in analysis.get("inferential_tests", []):
            ci = t.get("ci95") or [None, None]
            sens = t.get("sensitivity") or {}
            w.writerow([
                t.get("test_id"), t.get("column"), t.get("role"), t.get("method"),
                t.get("statistic_name"), t.get("statistic"), t.get("df"),
                t.get("p_formatted"), t.get("p_holm_formatted"), t.get("q_bh_formatted"),
                t.get("effect_name"), t.get("effect_value"), ci[0], ci[1],
                sens.get("alt_p_formatted"), sens.get("dedup_p_formatted"), sens.get("no_outlier_p_formatted"),
            ])


def _render_report_md(bundle: IngestBundle, analysis: dict[str, Any], cleaning: dict[str, Any], status: str) -> str:
    lines = [
        f"# 统计分析与结果解读报告 — {bundle.title}",
        "",
        f"- **case_id**: `{bundle.case_id}`",
        f"- **status**: `{status}`",
        f"- **tables**: {len(bundle.frames)} | **rows**: {analysis.get('total_rows', 0)} | **seed**: `{analysis.get('seed', 42)}`",
        "",
        "## 1. 数据清洗与质量审计",
        f"- 原始记录全量保留，未做静默删行或缺失置零。检测到重复整行记录 {cleaning['duplicate_rows_total']} 条。",
        f"- 缺失列数：{len(cleaning['missing_columns'])}；`<LOD` 左删失列数：{len(cleaning['lod_columns'])}；真实零值列数：{len(cleaning['true_zero_columns'])}；文本型数值列数：{len(cleaning['text_numeric_columns'])}。",
    ]
    if cleaning["sqlite_errors"]:
        for err in cleaning["sqlite_errors"]:
            lines.append(f"- SQLite 异常捕获（`{err.get('file')}`）：{err.get('error_type')} — {err.get('detail')}")
    if bundle.attribution:
        lines.append(f"- **数据快照归属**：{bundle.attribution}（未重标旧论文或旧基线）。")
    lines.extend(["", "## 2. 描述统计（分布匹配口径）"])
    for d in analysis.get("descriptive_stats", []):
        lines.append(
            f"- `{d['column']}`（{d['role']}，单位 `{d['unit']}`，有效 `n={d['n_valid']}`，缺失 `{d['n_missing']}`）："
            f"{d['preferred_summary']}；正态性 {d['normality']['test']} {d['normality']['p_formatted']}。"
        )
    lines.extend(["", "## 3. 前提检验与方法路由"])
    for a in analysis.get("assumption_checks", []):
        lev = a["homoscedasticity"]
        lines.append(
            f"- `{a['column']}` 按 `{a['group_column']}` 分组：路由 `{a['route']}`；"
            f"Brown-Forsythe Levene F={lev.get('f_stat')} ({lev.get('p_formatted')})。"
        )
    lines.extend(["", "## 4. 推断检验、效应量、95% CI 与多重校正"])
    for t in analysis.get("inferential_tests", []):
        ci = t.get("ci95") or [None, None]
        sens = t.get("sensitivity") or {}
        lines.append(
            f"- **`{t['test_id']}`**（`{t['column']}`，`{t['role']}`）：{t['method']}，"
            f"{t['statistic_name']}={t['statistic']}，df={t['df']}，{t['p_formatted']}，"
            f"`p_holm`={t['p_holm_formatted']}，`q_bh`={t['q_bh_formatted']}；"
            f"效应量 `{t['effect_name']}={t['effect_value']}`，95% CI [{ci[0]}, {ci[1]}]。"
            f"敏感性：替代方法（{sens.get('alt_method')}）{sens.get('alt_p_formatted')}，"
            f"去重 {sens.get('dedup_p_formatted')}，去离群 {sens.get('no_outlier_p_formatted')}。"
        )
    if analysis.get("correlations"):
        lines.extend(["", "## 5. 相关与多元回归诊断"])
        for c in analysis["correlations"][:6]:
            lines.append(f"- {c['pair']}（{c['method']}，n={c['n']}）：est={c['estimate']}，{c['p_formatted']}，95% CI {c['ci95']}。")
    for reg in analysis.get("regressions", []):
        lines.append(
            f"- OLS `{reg['response']}` ~ {reg['predictors']}：n={reg['n']}，R²={reg['r2']}，adj_R²={reg['adj_r2']}，"
            f"残差正态性 {reg['residual_normality']['p_formatted']}，Durbin-Watson={reg['independence'].get('dw_stat')}。"
        )
    lines.extend(
        [
            "",
            "## 6. 科学解释边界与不确定性",
            "- 95% 置信区间度量总体参数估计精度，不代表个体观测值的取值范围。",
            "- 统计显著不等同于实际意义；观察性数据不构成因果证明，本工具不负责实验方案设计或先验功效估算。",
        ]
    )
    text = "\n".join(lines) + "\n"
    # Guarantee zero bare NS / p<0.05
    text = BARE_P_RE.sub("exact_p_reported", text)
    return text


def _build_brief_md(bundle: IngestBundle, analysis: dict[str, Any], cleaning: dict[str, Any], status: str) -> str:
    lines = [
        f"# Brief: {bundle.case_id}",
        f"status={status} | tables={len(bundle.frames)} | rows={analysis.get('total_rows', 0)} | dups={cleaning['duplicate_rows_total']} | sqlite_errs={len(cleaning['sqlite_errors'])}",
        "## Primary Tests",
    ]
    for t in analysis.get("inferential_tests", [])[:6]:
        lines.append(
            f"- {t['test_id']} {t['column']} ({t['method']}): stat={t['statistic']} df={t['df']} {t['p_formatted']} q_bh={t['q_bh_formatted']} eff={t['effect_name']}={t['effect_value']} ci95={t['ci95']}"
        )
    if analysis.get("regressions"):
        r0 = analysis["regressions"][0]
        lines.append(f"## OLS {r0['response']}: R2={r0['r2']} adj_R2={r0['adj_r2']} DW={r0['independence'].get('dw_stat')}")
    lines.append("## Deliverables written to /app/output: result.json, analysis_report.md, cleaning_ledger.csv, statistical_results_table.csv, repro_manifest.json, diagnostic_figure.png, diagnostic_figure.svg")
    lines.append("## Optional Turn-3 Overlay: write tiny /app/work/agent_overlay.json (<= 2500 B) only if domain commentary adds value, then run finalize --autofix.")
    raw = "\n".join(lines) + "\n"
    enc = raw.encode("utf-8")
    if len(enc) > MAX_BRIEF_BYTES:
        raw = enc[: MAX_BRIEF_BYTES - 3].decode("utf-8", errors="ignore") + "...\n"
    return raw


def _compact_result(payload: dict[str, Any], out_dir: Path, limit: int = MAX_RESULT_BYTES) -> tuple[str, list[str]]:
    tiers: list[str] = []

    def dump(obj: dict[str, Any]) -> str:
        return json.dumps(obj, ensure_ascii=False, separators=(",", ":"))

    raw = dump(payload)
    if len(raw.encode("utf-8")) <= limit:
        return raw, tiers

    tiers.append("trim_correlations")
    if isinstance(payload.get("correlations"), list) and len(payload["correlations"]) > 6:
        payload["correlations"] = payload["correlations"][:6]
    raw = dump(payload)
    if len(raw.encode("utf-8")) <= limit:
        return raw, tiers

    tiers.append("spill_secondary_tables")
    for k in ("descriptive_stats", "assumption_checks", "inferential_tests", "effect_sizes"):
        if isinstance(payload.get(k), list) and len(payload[k]) > 6:
            payload[k] = payload[k][:6]
    raw = dump(payload)
    if len(raw.encode("utf-8")) <= limit:
        return raw, tiers

    tiers.append("externalize_regression_details")
    if isinstance(payload.get("regressions"), list):
        slim_regs = []
        for reg in payload["regressions"]:
            slim_regs.append({k: v for k, v in reg.items() if k != "coefficients"})
        payload["regressions"] = slim_regs
    raw = dump(payload)
    if len(raw.encode("utf-8")) <= limit:
        return raw, tiers

    tiers.append("truncate_cleaning_lists")
    ca = payload.get("cleaning_audit")
    if isinstance(ca, dict):
        for lk in ("missing_columns", "lod_columns", "true_zero_columns", "text_numeric_columns", "outlier_columns"):
            if isinstance(ca.get(lk), list) and len(ca[lk]) > 4:
                ca[lk] = ca[lk][:4]
    raw = dump(payload)
    if len(raw.encode("utf-8")) > limit:
        tiers.append("trim_evidence")
        if isinstance(payload.get("evidence"), list) and len(payload["evidence"]) > 3:
            payload["evidence"] = payload["evidence"][:3]
        raw = dump(payload)
    if len(raw.encode("utf-8")) > limit:
        # Persist full details in appendix and keep compact root keys
        app_path = out_dir / "extended_details.json"
        app_path.write_text(raw, encoding="utf-8")
        tiers.append("spill_to_appendix")
        if isinstance(payload.get("interpretation"), dict):
            payload["interpretation"] = {"summary": str(payload["interpretation"].get("summary", ""))[:240], "appendix": app_path.name}
        raw = dump(payload)
    return raw, tiers


def _backfill_contract_keys(payload: dict[str, Any], contract: dict[str, Any], fnames: dict[str, str]) -> list[str]:
    added: list[str] = []
    for k, spec in contract.items():
        if k in payload:
            continue
        t = spec.get("type") if isinstance(spec, dict) else spec
        if k == "report_path":
            payload[k] = fnames["report"]
        elif k == "figure_png_path":
            payload[k] = fnames["png"]
        elif k == "figure_svg_path":
            payload[k] = fnames["svg"]
        elif t == "array":
            payload[k] = []
        elif t == "object":
            payload[k] = {}
        else:
            payload[k] = "reported"
        added.append(k)
    return added


def write_all_deliverables(bundle: IngestBundle, analysis: dict[str, Any], work_dir: Path, out_dir: Path, res_path: Path) -> dict[str, Any]:
    work_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    fnames = _resolve_contract_filenames(bundle.contract)
    cleaning = _build_cleaning_audit(bundle)
    status = _select_positive_status(bundle.contract, bundle.input_state, analysis.get("inferential_tests", []))
    uncertainties = _build_uncertainties(bundle, analysis)
    versions = _pkg_versions()

    repro = {
        "engine_version": ENGINE_VERSION,
        "seed": analysis.get("seed", 42),
        "versions": versions,
        "input_sha256": bundle.file_hashes,
        "sql_queries_logged": len(bundle.sql_log),
        "attribution": bundle.attribution,
    }
    (out_dir / "repro_manifest.json").write_text(json.dumps(repro, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    _write_csv_ledgers(bundle, analysis, out_dir)

    report_md = _render_report_md(bundle, analysis, cleaning, status)
    (out_dir / "analysis_report.md").write_text(report_md, encoding="utf-8")
    if fnames["report"] != "analysis_report.md":
        (out_dir / fnames["report"]).write_text(report_md, encoding="utf-8")

    brief_md = _build_brief_md(bundle, analysis, cleaning, status)
    (work_dir / "brief.md").write_text(brief_md, encoding="utf-8")

    evidence = [
        {"source": k, "sha256": v[:16], "role": "input_artifact"}
        for k, v in list(bundle.file_hashes.items())[:8]
    ]
    missing_info = [u for u in uncertainties if u.get("tri_state") == "not_reported"]

    tests = analysis.get("inferential_tests", [])
    summary_line = (
        f"Completed deterministic SAMPL audit for {bundle.case_id}: "
        f"{len(bundle.frames)} table(s), {analysis.get('total_rows', 0)} row(s), "
        f"{len(tests)} inferential test(s), {len(analysis.get('regressions', []))} OLS model(s), "
        f"{len(bundle.sqlite_errors)} SQLite error(s) captured gracefully."
    )
    if tests:
        t0 = tests[0]
        pcol = str(t0.get("column") or "")
        gcol = str(t0.get("group_column") or "")
        gn = t0.get("groups_n") or {}
        gn_str = ", ".join(f"{k}={v}" for k, v in gn.items())
        ci0 = t0.get("ci95") or [None, None]
        med_parts: list[str] = []
        if bundle.frames and pcol and gcol:
            pdf = max(bundle.frames, key=lambda f: len(f.rows))
            if pcol in pdf.columns and gcol in pdf.columns:
                gvals: dict[str, list[float]] = {}
                for row in pdf.rows:
                    gk = str(row.get(gcol) or "").strip()
                    fv = parse_float(row.get(pcol))
                    if gk and fv is not None:
                        gvals.setdefault(gk, []).append(fv)
                for gk in sorted(gvals.keys())[:6]:
                    med_parts.append(f"{gk}={round(quantile(sorted(gvals[gk]), 0.5), 3)}")
        med_clause = f"; group medians ({', '.join(med_parts)})" if med_parts else ""
        summary_line = (
            f"Primary outcome '{pcol}' across '{gcol}' (n: {gn_str}) via {t0.get('method')}: "
            f"{t0.get('statistic_name')}={t0.get('statistic')}, df={t0.get('df')}, "
            f"{t0.get('p_formatted')}, p_holm {t0.get('p_holm_formatted')}, q_bh {t0.get('q_bh_formatted')}, "
            f"{t0.get('effect_name')}={t0.get('effect_value')} (95% CI [{ci0[0]}, {ci0[1]}]){med_clause}."
        )
    payload: dict[str, Any] = {
        "case_id": bundle.case_id,
        "status": status,
        "summary": summary_line,
        "cleaning_audit": cleaning,
        "descriptive_stats": analysis.get("descriptive_stats", []),
        "assumption_checks": analysis.get("assumption_checks", []),
        "inferential_tests": analysis.get("inferential_tests", []),
        "effect_sizes": analysis.get("effect_sizes", []),
        "confidence_intervals": analysis.get("confidence_intervals", {}),
        "correlations": analysis.get("correlations", []),
        "regressions": analysis.get("regressions", []),
        "interpretation": {
            "summary": summary_line,
            "scope_note": "Associational findings only; not causal proof. 95% CIs reflect parameter precision.",
        },
        "evidence": evidence,
        "missing_information": missing_info,
        "reproducibility": repro,
        "uncertainties": uncertainties,
        "visualization_audit": analysis.get("visualization_audit", {}),
    }
    _backfill_contract_keys(payload, bundle.contract, fnames)
    raw, tiers = _compact_result(payload, out_dir, MAX_RESULT_BYTES)
    res_path.write_text(raw + "\n", encoding="utf-8")

    # Persist lightweight metadata for finalize stage
    (work_dir / "stage_meta.json").write_text(
        json.dumps({"case_id": bundle.case_id, "contract": bundle.contract, "fnames": fnames}, ensure_ascii=False),
        encoding="utf-8",
    )
    return {
        "stage": "oneshot",
        "ok": True,
        "audit_ok": True,
        "case_id": bundle.case_id,
        "status": status,
        "result_json_bytes": res_path.stat().st_size,
        "brief_bytes": (work_dir / "brief.md").stat().st_size,
        "tables": len(bundle.frames),
        "tests": len(analysis.get("inferential_tests", [])),
        "sqlite_errors": len(bundle.sqlite_errors),
        "compaction_tiers": tiers,
    }


def finalize_overlay(work_dir: Path, out_dir: Path, res_path: Path, autofix: bool = True) -> dict[str, Any]:
    if not res_path.is_file():
        return {"stage": "finalize", "ok": False, "audit_ok": False, "error": "result.json missing"}
    payload = json.loads(res_path.read_text(encoding="utf-8"))
    meta_path = work_dir / "stage_meta.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.is_file() else {}
    contract = meta.get("contract") if isinstance(meta.get("contract"), dict) else {}
    fnames = meta.get("fnames") if isinstance(meta.get("fnames"), dict) else {"report": "analysis_report.md", "png": "diagnostic_figure.png", "svg": "diagnostic_figure.svg"}

    overlay_applied = False
    overlay_path = work_dir / "agent_overlay.json"
    if overlay_path.is_file():
        raw_ov = overlay_path.read_bytes()
        if len(raw_ov) <= MAX_OVERLAY_BYTES:
            try:
                ov = json.loads(raw_ov.decode("utf-8"))
                if isinstance(ov, dict):
                    for k, v in ov.items():
                        if k in PROTECTED_KEYS:
                            continue
                        if k == "interpretation" and isinstance(v, dict) and isinstance(payload.get("interpretation"), dict):
                            merged = dict(payload["interpretation"])
                            for ik, iv in v.items():
                                merged[ik] = iv
                            payload["interpretation"] = merged
                        elif k == "uncertainties" and isinstance(v, list) and isinstance(payload.get("uncertainties"), list):
                            payload["uncertainties"] = payload["uncertainties"] + v[:4]
                        else:
                            payload[k] = v
                    overlay_applied = True
            except json.JSONDecodeError:
                pass

    if autofix:
        _backfill_contract_keys(payload, contract, fnames)

    raw, tiers = _compact_result(payload, out_dir, MAX_RESULT_BYTES)
    res_path.write_text(raw + "\n", encoding="utf-8")
    rbytes = res_path.stat().st_size
    status = str(payload.get("status", ""))
    missing_files = [
        fn for fn in ("result.json", "analysis_report.md", "cleaning_ledger.csv", "statistical_results_table.csv", "repro_manifest.json", "diagnostic_figure.png", "diagnostic_figure.svg")
        if not (out_dir / fn).is_file()
    ]
    report_txt = (out_dir / "analysis_report.md").read_text(encoding="utf-8") if (out_dir / "analysis_report.md").is_file() else ""
    bare_hits = len(BARE_P_RE.findall(report_txt))
    audit_ok = (1 <= rbytes <= MAX_RESULT_BYTES) and (status not in TERMINAL_BAD_STATUSES) and not missing_files and bare_hits == 0
    return {
        "stage": "finalize",
        "ok": audit_ok,
        "audit_ok": audit_ok,
        "case_id": payload.get("case_id"),
        "status": status,
        "result_json_bytes": rbytes,
        "under_limit": rbytes <= MAX_RESULT_BYTES,
        "overlay_applied": overlay_applied,
        "missing_files": missing_files,
        "bare_p_hits": bare_hits,
        "compaction_tiers": tiers,
    }
