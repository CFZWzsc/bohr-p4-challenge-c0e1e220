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

from sampl_kit import MAX_RESULT_BYTES, MAX_STDOUT_BYTES, RNG_SEED  # noqa: E402
from sampl_kit.compute import run_analysis  # noqa: E402
from sampl_kit.deliver import finalize_overlay, write_all_deliverables  # noqa: E402
from sampl_kit.ingest import ingest_input  # noqa: E402


def _emit(payload: dict[str, Any]) -> None:
    raw = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    if len(raw.encode("utf-8")) > MAX_STDOUT_BYTES - 4:
        slim = {k: payload[k] for k in ("stage", "ok", "audit_ok", "case_id", "status", "result_json_bytes", "error") if k in payload}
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
        # 1. Dirty CSV + 3 groups + duplicate + LOD + text-numeric
        d1 = root / "c1"
        d1.mkdir()
        (d1 / "case.json").write_text(json.dumps({"case_id": "st-csv-3arm", "group_column": "arm", "y_column": "score", "predictors": ["x1"], "output_contract": {"case_id": "string", "status": {"enum": ["answered", "partial", "insufficient_input"]}}}), encoding="utf-8")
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
        checks["csv_3arm_ok"] = r1["ok"] and r1["status"] == "answered" and 1 <= r1["result_json_bytes"] <= MAX_RESULT_BYTES and r1["tests"] >= 1

        # 2. Overlay merge via finalize
        (root / "w1" / "agent_overlay.json").write_text(json.dumps({"interpretation": {"analyst_note": "Overlay verified."}}), encoding="utf-8")
        f1 = finalize_overlay(root / "w1", root / "o1", root / "o1" / "result.json", autofix=True)
        merged = json.loads((root / "o1" / "result.json").read_text(encoding="utf-8"))
        checks["overlay_merge_ok"] = f1["ok"] and f1["overlay_applied"] and merged["interpretation"].get("analyst_note") == "Overlay verified."

        # 3. Corrupt SQLite handled gracefully
        d2 = root / "c2"
        d2.mkdir()
        (d2 / "case.json").write_text(json.dumps({"case_id": "st-corrupt-db"}), encoding="utf-8")
        (d2 / "broken.sqlite").write_bytes(b"NOT_A_REAL_SQLITE_HEADER_1234567890")
        b2 = ingest_input(d2)
        a2 = run_analysis(b2, root / "o2" / "diagnostic_figure.png", root / "o2" / "diagnostic_figure.svg")
        r2 = write_all_deliverables(b2, a2, root / "w2", root / "o2", root / "o2" / "result.json")
        checks["corrupt_sqlite_graceful"] = r2["ok"] and r2["sqlite_errors"] >= 1

        # 4. Valid SQLite table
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

        # 5. Empty {} input
        d4 = root / "c4"
        d4.mkdir()
        (d4 / "case.json").write_text("{}", encoding="utf-8")
        b4 = ingest_input(d4)
        a4 = run_analysis(b4, root / "o4" / "diagnostic_figure.png", root / "o4" / "diagnostic_figure.svg")
        r4 = write_all_deliverables(b4, a4, root / "w4", root / "o4", root / "o4" / "result.json")
        checks["empty_input_graceful"] = r4["ok"] and r4["status"] == "insufficient_input"

    ok = all(checks.values())
    return {"stage": "selftest", "ok": ok, "checks": checks}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="sampl-audit-kit CLI")
    parser.add_argument("command", nargs="?", choices=("oneshot", "finalize", "audit"), default=None)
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
        out = finalize_overlay(work_dir, out_dir, res_path, autofix=args.autofix or True)
        _emit(out)
        return 0 if out.get("ok") else 1

    bundle = ingest_input(in_path)
    png_name = "diagnostic_figure.png"
    svg_name = "diagnostic_figure.svg"
    analysis = run_analysis(bundle, out_dir / png_name, out_dir / svg_name, seed=args.seed)
    summary = write_all_deliverables(bundle, analysis, work_dir, out_dir, res_path)
    _emit(summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
