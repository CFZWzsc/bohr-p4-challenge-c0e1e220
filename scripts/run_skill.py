#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Thin CLI entrypoint for Stat-SAMPL SQLite Workbench (R0032 Wave-2).

Supports:
  - Flag mode (smoke_three_state & standalone):
      run_skill.py --selftest
      run_skill.py --input <dir> --output <dir> [--work <dir>] [--audit|--verify] [--autofix]
      run_skill.py --case <case.json> --output <result.json> [--work <dir>]
  - Subcommand mode (DeepSeek Harness 5-turn workflow):
      run_skill.py profile --input /input --work /app/work
      run_skill.py analyze --input /input --work /app/work --output /app/output
      run_skill.py audit --input /input --work /app/work --output /app/output [--autofix]
      run_skill.py verify --input /input --work /app/work --output /app/output [--autofix]
      run_skill.py oneshot --input /input --work /app/work --output /app/output
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
SCRIPT_ROOT = Path(__file__).resolve().parent
if str(SCRIPT_ROOT) not in sys.path:
    sys.path.insert(0, str(SCRIPT_ROOT))

from stat_sampl_workbench import DEFAULT_SEED, STDOUT_BYTE_LIMIT  # noqa: E402
from stat_sampl_workbench.prose_table_auditor import ProseTableAuditor  # noqa: E402
from stat_sampl_workbench.sampl_inference_core import SamplInferenceEngine, build_initial_result_payload  # noqa: E402
from stat_sampl_workbench.selftest_suite import WorkbenchSelfTest  # noqa: E402
from stat_sampl_workbench.tabular_sqlite_sniffer import TabularSqliteSniffer, emit_profile_artifacts  # noqa: E402

SUBCOMMANDS = frozenset({"profile", "analyze", "audit", "verify", "oneshot"})


def emit_compact_stdout(payload: dict[str, Any]) -> None:
    raw = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    if len(raw.encode("utf-8")) > STDOUT_BYTE_LIMIT - 4:
        slim = {
            k: v
            for k, v in payload.items()
            if k
            in (
                "stage",
                "ok",
                "audit_ok",
                "status",
                "case_id",
                "result_json_bytes",
                "missing_path_files",
                "tables",
                "tests",
                "regressions",
                "error_count",
                "passed",
                "total",
            )
        }
        raw = json.dumps(slim, ensure_ascii=False, separators=(",", ":"))
    print(raw)


def _resolve_paths(
    input_arg: str | None, case_arg: str | None, work_arg: str | None, out_arg: str | None
) -> tuple[Path, Path, Path, Path]:
    if case_arg:
        in_path = Path(case_arg)
    elif input_arg:
        in_path = Path(input_arg)
    else:
        in_path = Path("/input")

    if out_arg:
        raw_out = Path(out_arg)
        if raw_out.suffix.lower() == ".json":
            out_dir = raw_out.parent
            res_path = raw_out
        else:
            out_dir = raw_out
            res_path = raw_out / "result.json"
    else:
        out_dir = Path("/app/output")
        res_path = out_dir / "result.json"

    work_dir = Path(work_arg) if work_arg else (out_dir.parent / "work" if out_arg else Path("/app/work"))
    return in_path, work_dir, out_dir, res_path


def _run_profile(in_path: Path, work_dir: Path) -> dict[str, Any]:
    sniff = TabularSqliteSniffer(in_path).run()
    ctx_p, snap_p, imm_p = emit_profile_artifacts(sniff, work_dir)
    return {
        "stage": "profile",
        "ok": True,
        "input_state": sniff.input_state,
        "case_id": sniff.case_id,
        "tables": len(sniff.tables),
        "sqlite_dbs": len(sniff.sqlite_reports),
        "contract_keys": len(sniff.contract_keys),
        "context_pack": ctx_p.name,
        "snapshot_json": snap_p.name,
        "immutability_json": imm_p.name,
    }


def _run_analyze(in_path: Path, work_dir: Path, out_dir: Path, res_path: Path, seed: int) -> dict[str, Any]:
    sniff = TabularSqliteSniffer(in_path).run()
    emit_profile_artifacts(sniff, work_dir)
    engine = SamplInferenceEngine(sniff, seed=seed)
    bundle = engine.execute_all(work_dir, out_dir)
    init_res = build_initial_result_payload(bundle)
    out_dir.mkdir(parents=True, exist_ok=True)
    res_path.write_text(json.dumps(init_res, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8")
    # Run initial non-destructive compaction on baseline result.json if oversized so Turn-1 early save is <= 20.5 KB
    if res_path.stat().st_size > 20500:
        in_dir = in_path.parent if in_path.is_file() else in_path
        ProseTableAuditor(in_dir, work_dir, out_dir).audit(autofix=True)
    return {
        "stage": "analyze",
        "ok": True,
        "input_state": bundle["input_state"],
        "case_id": bundle["case_id"],
        "status": bundle["status"],
        "tables": len(bundle["tables_summary"]),
        "sqlite_dbs": len(bundle["sqlite_audit"]),
        "tests": len(bundle["inferential_tests"]),
        "regressions": len(bundle["regressions"]),
        "correlations": len(bundle["correlations"]),
        "plot_created": bool((bundle.get("plot_info") or {}).get("created")),
        "report_path": bundle["expected_report_path"],
        "brief_path": "analysis_brief.md",
        "context_path": "context_pack.txt",
        "result_json_bytes": res_path.stat().st_size,
    }


def _run_audit(in_path: Path, work_dir: Path, out_dir: Path, autofix: bool) -> dict[str, Any]:
    in_dir = in_path.parent if in_path.is_file() else in_path
    auditor = ProseTableAuditor(in_dir, work_dir, out_dir)
    report = auditor.audit(autofix=autofix)
    out = report.to_compact_dict()
    out["ok"] = report.audit_ok
    return out


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Stat-SAMPL SQLite Workbench CLI")
    parser.add_argument("command", nargs="?", choices=sorted(SUBCOMMANDS), default=None, help="Optional workflow stage")
    parser.add_argument("--selftest", action="store_true", help="Run 7-scenario clean-room adversarial self-test")
    parser.add_argument("--input", dest="input_dir", default=None, help="Input directory containing case.json and datasets")
    parser.add_argument("--case", dest="case_file", default=None, help="Path to case.json")
    parser.add_argument("--work", dest="work_dir", default=None, help="Intermediate scratch directory")
    parser.add_argument("--output", "--out", dest="output_target", default=None, help="Output directory or result.json path")
    parser.add_argument("--audit", "--verify", "--finalize", dest="audit", action="store_true", help="Run Stage-2 audit")
    parser.add_argument("--autofix", action="store_true", help="Enable non-destructive contract alignment and lossless compaction")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Deterministic RNG seed (default: 42)")
    return parser


def main(argv: list[str] | None = None) -> int:
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(raw_argv)

    if args.selftest:
        res = WorkbenchSelfTest().run_all()
        emit_compact_stdout(res)
        return 0 if res["ok"] else 1

    in_path, work_dir, out_dir, res_path = _resolve_paths(args.input_dir, args.case_file, args.work_dir, args.output_target)
    cmd = args.command
    if cmd is None:
        cmd = "audit" if args.audit else "oneshot"

    try:
        if cmd == "profile":
            payload = _run_profile(in_path, work_dir)
        elif cmd == "analyze":
            payload = _run_analyze(in_path, work_dir, out_dir, res_path, args.seed)
        elif cmd in ("audit", "verify"):
            payload = _run_audit(in_path, work_dir, out_dir, autofix=args.autofix)
        else:  # oneshot
            _run_analyze(in_path, work_dir, out_dir, res_path, args.seed)
            payload = _run_audit(in_path, work_dir, out_dir, autofix=True)
            payload["stage"] = "oneshot"
        emit_compact_stdout(payload)
        return 0
    except Exception as exc:
        out_dir.mkdir(parents=True, exist_ok=True)
        fallback = {
            "case_id": "error-recovery",
            "status": "failed",
            "summary": f"Graceful runtime recovery: {exc}",
            "uncertainties": [{"item": "runtime_error", "tri_state": "not_reported", "detail": str(exc)}],
        }
        res_path.write_text(json.dumps(fallback, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8")
        emit_compact_stdout({"stage": cmd, "ok": False, "status": "failed", "error": str(exc)[:180]})
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
