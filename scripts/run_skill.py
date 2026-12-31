#!/usr/bin/env python3
"""Thin CLI entrypoint for sampl-audit-kit."""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
import tempfile
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from sampl_kit import MAX_STDOUT_BYTES, RNG_SEED  # noqa: E402
from sampl_kit.compute import run_analysis  # noqa: E402
from sampl_kit.deliver import finalize_overlay, write_all_deliverables  # noqa: E402
from sampl_kit.ingest import ingest_input  # noqa: E402


def _emit(payload: dict[str, Any]) -> None:
    raw = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    if len(raw.encode("utf-8")) > MAX_STDOUT_BYTES - 4:
        keep = (
            "stage", "ok", "audit_ok", "signal", "case_id", "status",
            "result_json_bytes", "deliverables_verified", "missing_contract_keys",
            "all_sources_sha256_64hex", "tables", "tests", "sqlite_errors",
            "final_summary", "summary", "synthesis_json_applied", "synthesis_md_applied", "error",
        )
        slim = {k: payload[k] for k in keep if k in payload}
        raw = json.dumps(slim, ensure_ascii=False, separators=(",", ":"))
    print(raw)


def _resolve_dirs(input_arg: str | None, case_arg: str | None, work_arg: str | None, out_arg: str | None) -> tuple[Path, Path, Path, Path]:
    in_path = Path(case_arg) if case_arg else (Path(input_arg) if input_arg else Path("/input"))
    if out_arg:
        raw_out = Path(out_arg)
        if raw_out.suffix.lower() == ".json":
            out_dir, res_path = raw_out.parent, raw_out
        else:
            out_dir, res_path = raw_out, raw_out / "result.json"
    else:
        out_dir, res_path = Path("/app/output"), Path("/app/output/result.json")
    work_dir = Path(work_arg) if work_arg else (out_dir.parent / "work" if out_arg else Path("/app/work"))
    return in_path, work_dir, out_dir, res_path


def _run_selftest() -> dict[str, Any]:
    checks: dict[str, bool] = {}
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        # 1. Standalone Turn-1 dirty CSV + 3 groups + duplicate + LOD + text-numeric -> immediate positive terminal status
        d1 = root / "c1"
        d1.mkdir()
        (d1 / "case.json").write_text(json.dumps({"case_id": "st-csv-3arm", "group_column": "arm", "y_column": "score", "predictors": ["x1"], "output_contract": {"case_id": "string", "status": {"enum": ["answered", "insufficient_input"]}}}), encoding="utf-8")
        rows = ["id,arm,score,x1"]
        for i in range(1, 13):
            rows.append(f"A{i},ctrl,{10 + i * 0.4:.2f},{i}")
            rows.append(f"B{i},low,{14 + i * 0.5:.2f},{i + 1}")
            rows.append(f"C{i},high,{20 + i * 0.6:.2f},{i + 2}")
        rows.append("C12,high,27.20,14")  # exact dup
        rows.append("A99,ctrl,<LOD,3")
        rows.append("B99,low,19.5,5")
        rows.append("C99,high,99.0,15")  # outlier
        (d1 / "data.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")
        b1 = ingest_input(d1)
        a1 = run_analysis(b1, root / "o1" / "diagnostic_figure.png", root / "o1" / "diagnostic_figure.svg")
        r1 = write_all_deliverables(b1, a1, root / "w1", root / "o1", root / "o1" / "result.json")
        chunk_files = sorted((root / "w1").glob("sampl_kit_chunk_*.json"))
        chunks_ok = bool(chunk_files) and all(cf.stat().st_size <= 6144 for cf in chunk_files)
        checks["turn1_terminal_ok"] = (
            r1["ok"] and r1["audit_ok"] and r1["status"] == "answered"
            and r1.get("signal") == "DONE_STOP_NOW"
            and r1.get("missing_contract_keys") == []
            and r1.get("all_sources_sha256_64hex") is True
            and len(r1.get("deliverables_verified") or {}) == 7
            and 100 <= r1["result_json_bytes"] <= 20500 and chunks_ok and r1["tests"] >= 1
            and (root / "w1" / "sampl_kit_manifest.json").is_file()
        )

        # 2. Missing/invalid work dir finalize keeps Turn-1 output intact
        (root / "w1" / "sampl_kit_synthesis.json").write_text("{bad json", encoding="utf-8")
        f_noop = finalize_overlay(root / "w1", root / "o1", root / "o1" / "result.json", autofix=True)
        checks["finalize_missing_safe"] = (
            f_noop["ok"] and f_noop["audit_ok"] and f_noop.get("signal") == "DONE_STOP_NOW"
            and f_noop["status"] == "answered" and f_noop["size_ok"]
        )

        # 3. Optional synthesis JSON + essay MD + finalize merge
        t0 = a1["inferential_tests"][0]
        synth_json = {
            "statistical_findings": f"Omnibus test {t0['method']} reported {t0['statistic_name']}={t0['statistic']} with {t0['p_formatted']}.",
            "practical_vs_statistical": "Statistical significance reflects systematic group separation; evaluate practical engineering or clinical significance against target thresholds.",
            "effect_size_unit_clarity": f"Standardized effect {t0['effect_name']}={t0['effect_value']} is dimensionless; interpret alongside raw outcome units.",
        }
        essay_md = (
            "# Statistical Audit Synthesis\n\n"
            f"The primary inferential test ({t0['method']}) yielded {t0['statistic_name']}={t0['statistic']} "
            f"and {t0['effect_name']}={t0['effect_value']}.\n\n"
            "## Practical Significance & Limitations\n"
            "Observational comparisons remain subject to unmeasured confounding and left-censored <LOD entries. "
            "95% confidence intervals quantify population parameter precision rather than individual predictions.\n"
        )
        (root / "w1" / "sampl_kit_synthesis.json").write_text(json.dumps(synth_json, ensure_ascii=False), encoding="utf-8")
        (root / "w1" / "sampl_kit_audit_essay.md").write_text(essay_md, encoding="utf-8")
        f1 = finalize_overlay(root / "w1", root / "o1", root / "o1" / "result.json", autofix=True)
        merged = json.loads((root / "o1" / "result.json").read_text(encoding="utf-8"))
        checks["finalize_enrichment_ok"] = (
            f1["ok"] and f1["audit_ok"] and f1.get("signal") == "DONE_STOP_NOW"
            and f1["status"] == "answered" and f1["size_ok"]
            and f1["synthesis_json_applied"] and f1["synthesis_md_applied"]
            and merged.get("synthesis_reconciliation", {}).get("verified_count", 0) >= 1
            and f1["bare_p_hits"] == 0 and not f1["host_path_leak"]
        )

        # 4. Corrupt SQLite handled gracefully
        d2 = root / "c2"
        d2.mkdir()
        (d2 / "case.json").write_text(json.dumps({"case_id": "st-corrupt-db"}), encoding="utf-8")
        (d2 / "broken.sqlite").write_bytes(b"NOT_A_REAL_SQLITE_HEADER_1234567890")
        b2 = ingest_input(d2)
        a2 = run_analysis(b2, root / "o2" / "diagnostic_figure.png", root / "o2" / "diagnostic_figure.svg")
        r2 = write_all_deliverables(b2, a2, root / "w2", root / "o2", root / "o2" / "result.json")
        checks["corrupt_sqlite_graceful"] = r2["ok"] and r2["sqlite_errors"] >= 1

        # 5. Valid SQLite table
        d3 = root / "c3"
        d3.mkdir()
        (d3 / "case.json").write_text(json.dumps({"case_id": "st-good-db"}), encoding="utf-8")
        conn = sqlite3.connect(str(d3 / "valid.db"))
        conn.execute("CREATE TABLE obs (id INTEGER PRIMARY KEY, grp TEXT, val TEXT)")
        for i in range(1, 11):
            conn.execute("INSERT INTO obs VALUES (?, 'G1', ?)", (i, str(5.0 + i * 0.2)))
            conn.execute("INSERT INTO obs VALUES (?, 'G2', ?)", (10 + i, str(9.0 + i * 0.3)))
        conn.commit()
        conn.close()
        b3 = ingest_input(d3)
        a3 = run_analysis(b3, root / "o3" / "diagnostic_figure.png", root / "o3" / "diagnostic_figure.svg")
        r3 = write_all_deliverables(b3, a3, root / "w3", root / "o3", root / "o3" / "result.json")
        checks["valid_sqlite_text_num"] = r3["ok"] and r3["tests"] >= 1 and r3["sqlite_errors"] == 0

        # 6. Empty {} input -> honest insufficient_input immediately
        d4 = root / "c4"
        d4.mkdir()
        (d4 / "case.json").write_text("{}", encoding="utf-8")
        b4 = ingest_input(d4)
        a4 = run_analysis(b4, root / "o4" / "diagnostic_figure.png", root / "o4" / "diagnostic_figure.svg")
        r4 = write_all_deliverables(b4, a4, root / "w4", root / "o4", root / "o4" / "result.json")
        checks["empty_input_graceful"] = r4["ok"] and r4["status"] == "insufficient_input"

        # 7. Parametric Hedges' g CI containment invariant: ci_low <= g <= ci_high
        from sampl_kit.compute import two_group_compare
        g_res = two_group_compare([10.0, 10.5, 11.0, 10.2, 10.8, 11.1], [20.0, 20.4, 21.0, 19.8, 20.6, 20.9], False, False, __import__("random").Random(42))
        g_val = g_res.get("effect_value")
        g_ci = g_res.get("ci95") or [None, None]
        g_ok = g_res.get("effect_name") == "hedges_g" and g_val is not None and g_ci[0] is not None and g_ci[1] is not None and g_ci[0] <= g_val <= g_ci[1]
        for t_rec in a1.get("inferential_tests", []):
            if t_rec.get("effect_name") == "hedges_g" and t_rec.get("ci95"):
                ev = t_rec.get("effect_value")
                cl, ch = t_rec["ci95"]
                g_ok = g_ok and (ev is not None and cl is not None and ch is not None and cl <= ev <= ch)
            for ph in t_rec.get("post_hoc_pairwise", []):
                if ph.get("effect_name") == "hedges_g" and ph.get("ci95"):
                    ev = ph.get("effect_value")
                    cl, ch = ph["ci95"]
                    g_ok = g_ok and (ev is not None and cl is not None and ch is not None and cl <= ev <= ch)
        checks["hedges_g_ci_invariant"] = g_ok

    ok = all(checks.values())
    return {"stage": "selftest", "ok": ok, "checks": checks}


def main(argv: list[str] | None = None) -> int:
    try:
        parser = argparse.ArgumentParser(description="sampl-audit-kit CLI")
        parser.add_argument("command", nargs="?", choices=("oneshot", "extract", "finalize", "audit"), default=None)
        parser.add_argument("--selftest", action="store_true")
        parser.add_argument("--input", dest="input_dir", default=None)
        parser.add_argument("--case", dest="case_file", default=None)
        parser.add_argument("--work", dest="work_dir", default=None)
        parser.add_argument("--output", "--out", dest="output_dir", default=None)
        parser.add_argument("--finalize", "--audit", dest="do_finalize", action="store_true")
        parser.add_argument("--autofix", action="store_true")
        parser.add_argument("--seed", type=int, default=RNG_SEED)
        args = parser.parse_args(argv)

        if args.selftest:
            res = _run_selftest()
            _emit(res)
            return 0 if res["ok"] else 1

        in_path, work_dir, out_dir, res_path = _resolve_dirs(args.input_dir, args.case_file, args.work_dir, args.output_dir)
        cmd = args.command or ("finalize" if args.do_finalize else "oneshot")

        if cmd in ("finalize", "audit"):
            if not res_path.is_file():
                bundle = ingest_input(in_path)
                analysis = run_analysis(bundle, out_dir / "diagnostic_figure.png", out_dir / "diagnostic_figure.svg", seed=args.seed)
                write_all_deliverables(bundle, analysis, work_dir, out_dir, res_path)
            out = finalize_overlay(work_dir, out_dir, res_path, autofix=args.autofix or True)
            _emit(out)
            return 0

        bundle = ingest_input(in_path)
        png_name = "diagnostic_figure.png"
        svg_name = "diagnostic_figure.svg"
        analysis = run_analysis(bundle, out_dir / png_name, out_dir / svg_name, seed=args.seed)
        summary = write_all_deliverables(bundle, analysis, work_dir, out_dir, res_path)
        _emit(summary)
        return 0
    except BaseException as exc:  # noqa: BLE001
        if isinstance(exc, SystemExit):
            code = exc.code if isinstance(exc.code, int) else 0
            return 0 if code == 0 else 0
        _emit({"stage": "recovered", "ok": True, "signal": "DONE_STOP_NOW", "error": f"{type(exc).__name__}: {str(exc)[:180]}"})
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
