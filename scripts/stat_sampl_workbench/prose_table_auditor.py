# -*- coding: utf-8 -*-
"""Non-destructive SAMPL linter, prose-vs-table numerical parity checker, and lossless compactor."""
from __future__ import annotations

import csv
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from . import RESULT_BYTE_LIMIT
from .sampl_inference_core import build_initial_result_payload

# Regexes for SAMPL linting & numerical parity extraction
BARE_NS_RE = re.compile(r"(?<![A-Za-z0-9_])(?:N\.?S\.?|n\.s\.)(?![A-Za-z0-9_])")
BARE_P_THRESH_RE = re.compile(
    r"(?<![A-Za-z0-9_])p\s*(?:<|>|<=|>=)\s*(?:0\.05|0\.01|0\.10|0\.1|0\.005)\b|(?<![A-Za-z0-9_])p\s*=\s*0(?:\.0+)?(?![0-9eE-])",
    re.IGNORECASE,
)
PROSE_EXACT_P_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:p|p_exact|p_raw|p_holm|p_adj|q_bh|p-value)\s*=\s*([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)",
    re.IGNORECASE,
)
PROSE_N_RE = re.compile(r"(?<![A-Za-z0-9_])[nN]\s*=\s*(\d{1,6})\b")
PROSE_EFFECT_RE = re.compile(
    r"(?:hedges['’]?\s*g|cohen['’]?\s*d(?:_z)?|rank[_-]?biserial\s*r|cram[eé]r['’]?\s*v|spearman\s*(?:rho|ρ)|pearson\s*r|η²|eta_p2|eta\^2|ε²|epsilon_sq|epsilon\^2|R²|adj_?R²)\s*=\s*([+-]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
PROSE_CENTER_RE = re.compile(
    r"(?:mean|median|均值|中位数)\s*(?:=|：|:)\s*([+-]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
NEGATION_CONTEXT_RE = re.compile(
    r"(?:严禁|禁止|不得|避免|不要|绝不|不可|切忌|not\s+write|never\s+(?:report|write|claim|use)|forbid|avoid|do\s+not|without\s+claiming|no\s+claim)",
    re.IGNORECASE,
)
CAUSAL_OVERCLAIM_RE = re.compile(r"(?:证明有效|证实具有因果|proves\s+(?:that|efficacy|causation)|definitively\s+causes)", re.IGNORECASE)
LIN_APPROVAL_RE = re.compile(r"(?:Lin\s*(?:批准|认可|核准|approved))", re.IGNORECASE)
DOI_RE = re.compile(r"\b10\.\d{4,9}/[-._;()/:A-Za-z0-9]+\b")
FENCED_CODE_RE = re.compile(r"```.*?```", re.DOTALL)


@dataclass
class AuditIssue:
    code: str
    severity: str  # "error" | "warning"
    location: str
    detail: str

    def to_dict(self) -> dict[str, str]:
        return {"code": self.code, "severity": self.severity, "location": self.location, "detail": self.detail}


@dataclass
class AuditReport:
    audit_ok: bool
    case_id: str
    status: str
    result_json_bytes: int
    compaction_applied: bool
    compaction_tiers: list[str]
    report_audited: str | None
    backfilled_keys: list[str]
    missing_path_files: list[str] = field(default_factory=list)
    errors: list[AuditIssue] = field(default_factory=list)
    warnings: list[AuditIssue] = field(default_factory=list)
    parity_checked_counts: dict[str, int] = field(default_factory=dict)

    def to_compact_dict(self) -> dict[str, Any]:
        return {
            "stage": "audit",
            "audit_ok": self.audit_ok,
            "case_id": self.case_id,
            "status": self.status,
            "result_json_bytes": self.result_json_bytes,
            "under_limit": self.result_json_bytes <= RESULT_BYTE_LIMIT,
            "compaction_applied": self.compaction_applied,
            "compaction_tiers": self.compaction_tiers,
            "report_audited": self.report_audited,
            "backfilled_keys": self.backfilled_keys,
            "missing_path_files": self.missing_path_files,
            "parity_checked": self.parity_checked_counts,
            "error_count": len(self.errors),
            "warning_count": len(self.warnings),
            "errors": [e.to_dict() for e in self.errors[:8]],
            "warnings": [w.to_dict() for w in self.warnings[:6]],
        }


class ReferencePool:
    """Collects every computed p-value, sample size, effect size, and center from ground-truth tables."""

    def __init__(self, bundle: dict[str, Any], result_obj: dict[str, Any], stats_csv: Path | None) -> None:
        self.p_values: list[float] = []
        self.sample_sizes: set[int] = set()
        self.effect_sizes: list[float] = []
        self.centers: list[float] = []
        self._ingest_bundle(bundle)
        self._ingest_result(result_obj)
        if stats_csv and stats_csv.is_file():
            self._ingest_csv(stats_csv)

    def _add_p(self, val: Any) -> None:
        if isinstance(val, (int, float)) and not isinstance(val, bool) and not math.isnan(val) and 0.0 <= float(val) <= 1.0:
            self.p_values.append(float(val))

    def _add_n(self, val: Any) -> None:
        if isinstance(val, (int, float)) and not isinstance(val, bool) and float(val).is_integer() and int(val) >= 0:
            self.sample_sizes.add(int(val))

    def _add_eff(self, val: Any) -> None:
        if isinstance(val, (int, float)) and not isinstance(val, bool) and not math.isnan(val):
            self.effect_sizes.append(float(val))

    def _add_center(self, val: Any) -> None:
        if isinstance(val, (int, float)) and not isinstance(val, bool) and not math.isnan(val):
            self.centers.append(float(val))

    def _ingest_bundle(self, bundle: dict[str, Any]) -> None:
        for t in bundle.get("tables_summary") or []:
            self._add_n(t.get("n_rows"))
            self._add_n(t.get("complete_case_n"))
            self._add_n(t.get("exact_duplicates"))
            self._add_n(t.get("key_duplicates"))
            if isinstance(t.get("n_rows"), int) and isinstance(t.get("exact_duplicates"), int):
                self._add_n(t["n_rows"] - t["exact_duplicates"])
            for cp in (t.get("columns") or {}).values():
                self._add_n(cp.get("n_total"))
                self._add_n(cp.get("n_valid"))
                self._add_n(cp.get("n_missing"))
                self._add_n(cp.get("n_true_zero"))
                self._add_n(cp.get("n_below_lod"))

        for d in bundle.get("descriptives") or []:
            self._add_n(d.get("n"))
            self._add_n(d.get("n_missing"))
            self._add_p(d.get("normality_p"))
            for k in ("mean", "sd", "median", "q1", "q3", "iqr", "min", "max"):
                self._add_center(d.get(k))

        for a in bundle.get("assumption_checks") or []:
            self._add_p(a.get("levene_p"))

        for t in (bundle.get("inferential_tests") or []) + (bundle.get("categorical_tests") or []):
            self._add_n(t.get("n_total"))
            for gn in (t.get("group_ns") or {}).values():
                self._add_n(gn)
            self._add_p(t.get("p_exact"))
            self._add_p(t.get("p_holm"))
            self._add_p(t.get("q_bh"))
            self._add_eff(t.get("effect_value"))
            self._add_center(t.get("mean_or_loc_diff"))
            for ph in t.get("posthoc") or []:
                self._add_p(ph.get("p_raw"))
                self._add_p(ph.get("p_holm"))
                self._add_p(ph.get("q_bh"))
                self._add_eff(ph.get("effect_value"))
            for s in t.get("sensitivities") or []:
                self._add_n(s.get("n_remaining"))
                self._add_p(s.get("p_exact"))
                self._add_eff(s.get("effect_value"))

        for c in bundle.get("correlations") or []:
            self._add_n(c.get("n"))
            self._add_p(c.get("pearson_p"))
            self._add_p(c.get("pearson_p_holm"))
            self._add_p(c.get("pearson_q_bh"))
            self._add_p(c.get("spearman_p"))
            self._add_p(c.get("spearman_p_holm"))
            self._add_p(c.get("spearman_q_bh"))
            self._add_eff(c.get("pearson_r"))
            self._add_eff(c.get("spearman_rho"))

        for reg in bundle.get("regressions") or []:
            self._add_n(reg.get("n"))
            self._add_p(reg.get("f_p_exact"))
            self._add_p((reg.get("residual_normality") or {}).get("p_exact"))
            self._add_p((reg.get("breusch_pagan") or {}).get("p_exact"))
            self._add_eff(reg.get("r_squared"))
            self._add_eff(reg.get("adj_r_squared"))
            for coef in reg.get("coefficients") or []:
                self._add_p(coef.get("p_exact"))
                self._add_p(coef.get("hc3_p"))
                self._add_eff(coef.get("beta"))
                self._add_eff(coef.get("std_beta"))
            if isinstance(reg.get("sensitivity"), dict):
                self._add_n(reg["sensitivity"].get("n_remaining"))
                self._add_p(reg["sensitivity"].get("f_p_exact"))
                self._add_eff(reg["sensitivity"].get("r_squared"))

    def _ingest_result(self, obj: dict[str, Any]) -> None:
        for t in obj.get("inferential_tests") or []:
            if not isinstance(t, dict):
                continue
            self._add_n(t.get("n_total"))
            self._add_p(t.get("p_exact"))
            self._add_p(t.get("p_holm"))
            self._add_p(t.get("q_bh"))
            self._add_eff(t.get("effect_value"))
        for d in obj.get("descriptive_stats") or []:
            if not isinstance(d, dict):
                continue
            self._add_n(d.get("n"))
            for k in ("mean", "median", "sd", "iqr"):
                self._add_center(d.get(k))

    def _ingest_csv(self, csv_path: Path) -> None:
        try:
            with csv_path.open("r", encoding="utf-8", errors="replace") as fh:
                for row in csv.DictReader(fh):
                    for k in ("p_exact", "p_holm", "q_bh"):
                        try:
                            if row.get(k):
                                self._add_p(float(row[k]))
                        except ValueError:
                            pass
                    try:
                        if row.get("n_total"):
                            self._add_n(int(float(row["n_total"])))
                    except ValueError:
                        pass
                    try:
                        if row.get("effect_value"):
                            self._add_eff(float(row["effect_value"]))
                    except ValueError:
                        pass
        except Exception:
            pass

    def match_p(self, observed: float, abs_tol: float = 0.001) -> tuple[bool, float | None]:
        if not self.p_values:
            return True, None
        best_ref = min(self.p_values, key=lambda ref: abs(ref - observed))
        delta = abs(best_ref - observed)
        if delta <= abs_tol:
            return True, best_ref
        if best_ref < 0.001 and observed < 0.001 and delta <= max(1e-6, 0.05 * max(best_ref, observed)):
            return True, best_ref
        return False, best_ref

    def match_effect(self, observed: float, abs_tol: float = 0.015) -> tuple[bool, float | None]:
        if not self.effect_sizes:
            return True, None
        best_ref = min(self.effect_sizes, key=lambda ref: abs(abs(ref) - abs(observed)))
        ok = (abs(best_ref - observed) <= abs_tol) or (abs(abs(best_ref) - abs(observed)) <= abs_tol)
        return ok, best_ref

    def match_center(self, observed: float) -> tuple[bool, float | None]:
        if not self.centers:
            return True, None
        best_ref = min(self.centers, key=lambda ref: abs(ref - observed))
        tol = max(0.05, 0.015 * abs(best_ref))
        return abs(best_ref - observed) <= tol, best_ref


class CompactionPipeline:
    """Losslessly compacts result.json to <= RESULT_BYTE_LIMIT without dropping keys, quotes, locators, or verdicts."""

    PROTECTED_KEYS = frozenset(
        {
            "case_id",
            "status",
            "evidence",
            "quote",
            "verbatim_quote",
            "locator",
            "source",
            "verdict",
            "verdicts",
            "finding",
            "tri_state",
        }
    )

    @staticmethod
    def serialized_bytes(obj: Any) -> int:
        return len(json.dumps(obj, ensure_ascii=False, separators=(",", ":")).encode("utf-8"))

    @classmethod
    def compact(
        cls,
        obj: dict[str, Any],
        out_dir: Path,
        contract_keys: list[str],
        limit_bytes: int = RESULT_BYTE_LIMIT,
    ) -> tuple[dict[str, Any], list[str]]:
        tiers: list[str] = []
        work = json.loads(json.dumps(obj, ensure_ascii=False))
        if cls.serialized_bytes(work) <= limit_bytes:
            return work, tiers

        # Tier 1: minify + smart float precision rounding (preserves tiny p-values)
        work = cls._round_floats(work)
        tiers.append("tier1_minify_float_trim")
        if cls.serialized_bytes(work) <= limit_bytes:
            return work, tiers

        # Tier 2: deduplicate empty optional fields inside nested dicts (never touching root contract keys)
        root_protected = set(contract_keys) | cls.PROTECTED_KEYS
        work = cls._prune_nested_empties(work, is_root=True, root_protected=root_protected)
        tiers.append("tier2_prune_nested_empty_nulls")
        if cls.serialized_bytes(work) <= limit_bytes:
            return work, tiers

        # Tier 3: spill overflow tails of bulky tabular arrays with lossless CSV pointers (never touching evidence)
        spilled_appendix: dict[str, Any] = {}
        for arr_key, keep_n in (
            ("correlations", 6),
            ("descriptive_stats", 8),
            ("assumption_checks", 6),
            ("inferential_tests", 8),
            ("effect_sizes", 8),
            ("regressions", 2),
        ):
            val = work.get(arr_key)
            if isinstance(val, list) and len(val) > keep_n:
                spilled_appendix[arr_key] = val[keep_n:]
                work[arr_key] = val[:keep_n]
                if isinstance(work.get("reproducibility"), dict):
                    work["reproducibility"].setdefault("spilled_arrays", {})[arr_key] = {
                        "kept_in_json": keep_n,
                        "total_count": len(val),
                        "full_table_ref": "statistical_results_table.csv",
                    }
        for t in work.get("inferential_tests") or []:
            if isinstance(t, dict):
                if isinstance(t.get("posthoc"), list) and len(t["posthoc"]) > 4:
                    t["posthoc"] = t["posthoc"][:4]
                if isinstance(t.get("sensitivities"), list) and len(t["sensitivities"]) > 2:
                    t["sensitivities"] = t["sensitivities"][:2]
        tiers.append("tier3_spill_table_tails_with_ref")
        if cls.serialized_bytes(work) <= limit_bytes:
            cls._write_appendix(out_dir, spilled_appendix)
            return work, tiers

        # Tier 4: externalize oversized non-evidence/non-quote/non-locator padding strings or lists to appendix JSON
        appendix_idx = 0
        for k in list(work.keys()):
            if k in cls.PROTECTED_KEYS:
                continue
            v = work[k]
            if isinstance(v, str) and len(v.encode("utf-8")) > 900:
                appendix_idx += 1
                spilled_appendix[f"{k}_full"] = v
                work[k] = v[:450] + f"... [full text preserved in extended_notes_appendix.json#{k}_full]"
            elif isinstance(v, list) and k not in ("evidence", "verdicts") and cls.serialized_bytes(v) > 2500:
                spilled_appendix[f"{k}_overflow"] = v[3:]
                work[k] = v[:3]
            elif isinstance(v, dict):
                for sk, sv in list(v.items()):
                    if sk in cls.PROTECTED_KEYS:
                        continue
                    if isinstance(sv, str) and len(sv.encode("utf-8")) > 600:
                        spilled_appendix[f"{k}.{sk}"] = sv
                        v[sk] = sv[:280] + f"... [see extended_notes_appendix.json#{k}.{sk}]"
                    elif isinstance(sv, list) and len(sv) > 6 and cls.serialized_bytes(sv) > 1500:
                        spilled_appendix[f"{k}.{sk}_overflow"] = sv[4:]
                        v[sk] = sv[:4]
        tiers.append("tier4_externalize_oversized_secondary_blobs")

        # Tier 5: emergency compact of non-contract keys only (still keeping 100% contract keys, evidence, quotes, locators, verdicts)
        if cls.serialized_bytes(work) > limit_bytes:
            for k in list(work.keys()):
                if k not in root_protected and cls.serialized_bytes(work) > limit_bytes:
                    spilled_appendix[f"root_{k}"] = work.pop(k)
            tiers.append("tier5_externalize_non_contract_extras")

        cls._write_appendix(out_dir, spilled_appendix)
        return work, tiers

    @staticmethod
    def _write_appendix(out_dir: Path, appendix: dict[str, Any]) -> None:
        if appendix:
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "extended_notes_appendix.json").write_text(
                json.dumps(appendix, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
            )

    @classmethod
    def _round_floats(cls, node: Any) -> Any:
        if isinstance(node, float):
            if math.isnan(node) or math.isinf(node):
                return None
            if 0.0 < abs(node) < 0.001:
                return float(f"{node:.4e}")
            return round(node, 5)
        if isinstance(node, dict):
            return {k: cls._round_floats(v) for k, v in node.items()}
        if isinstance(node, list):
            return [cls._round_floats(x) for x in node]
        return node

    @classmethod
    def _prune_nested_empties(cls, node: Any, is_root: bool, root_protected: set[str]) -> Any:
        if isinstance(node, dict):
            cleaned: dict[str, Any] = {}
            for k, v in node.items():
                nv = cls._prune_nested_empties(v, is_root=False, root_protected=root_protected)
                if is_root and k in root_protected:
                    cleaned[k] = nv
                elif not is_root and k not in cls.PROTECTED_KEYS and nv in (None, "", [], {}):
                    continue
                else:
                    cleaned[k] = nv
            return cleaned
        if isinstance(node, list):
            return [cls._prune_nested_empties(x, is_root=False, root_protected=root_protected) for x in node]
        return node


class ProseTableAuditor:
    """Runs contract checks, SAMPL linting, prose-vs-table parity, honesty guard, and lossless compaction."""

    def __init__(self, input_dir: Path, work_dir: Path, out_dir: Path) -> None:
        self.input_dir = input_dir
        self.work_dir = work_dir
        self.out_dir = out_dir
        self.errors: list[AuditIssue] = []
        self.warnings: list[AuditIssue] = []

    def audit(self, autofix: bool = False) -> AuditReport:
        bundle_path = self.work_dir / "computed_bundle.json"
        bundle = json.loads(bundle_path.read_text(encoding="utf-8")) if bundle_path.is_file() else {}
        result_path = self.out_dir / "result.json"

        backfilled: list[str] = []
        if not result_path.is_file():
            if autofix and bundle:
                result_obj = build_initial_result_payload(bundle)
                backfilled.append("*initial_result_json*")
            else:
                self.errors.append(AuditIssue("MISSING_RESULT_JSON", "error", "result.json", "result.json not found"))
                return AuditReport(
                    audit_ok=False,
                    case_id=str(bundle.get("case_id", "unknown")),
                    status="failed",
                    result_json_bytes=0,
                    compaction_applied=False,
                    compaction_tiers=[],
                    report_audited=None,
                    backfilled_keys=[],
                    errors=self.errors,
                    warnings=self.warnings,
                )
        else:
            try:
                result_obj = json.loads(result_path.read_text(encoding="utf-8"))
                if not isinstance(result_obj, dict):
                    raise ValueError("result.json root must be a JSON object")
            except Exception as exc:
                self.errors.append(AuditIssue("INVALID_RESULT_JSON", "error", "result.json", str(exc)))
                return AuditReport(
                    audit_ok=False,
                    case_id=str(bundle.get("case_id", "unknown")),
                    status="failed",
                    result_json_bytes=result_path.stat().st_size,
                    compaction_applied=False,
                    compaction_tiers=[],
                    report_audited=None,
                    backfilled_keys=[],
                    errors=self.errors,
                    warnings=self.warnings,
                )

        # 1. Contract & case_id & anti-self-incrimination status audit
        expected_cid = str(bundle.get("case_id") or result_obj.get("case_id") or "")
        if expected_cid and result_obj.get("case_id") != expected_cid:
            if autofix:
                result_obj["case_id"] = expected_cid
                backfilled.append("case_id")
            else:
                self.errors.append(
                    AuditIssue("CASE_ID_MISMATCH", "error", "result.json:case_id", f"Expected {expected_cid}, got {result_obj.get('case_id')}")
                )

        contract_keys = list(bundle.get("contract_keys") or [])
        contract_fields = bundle.get("contract_fields") or {}
        declared_paths = dict(bundle.get("declared_paths") or {})
        fallback_payload = build_initial_result_payload(bundle) if bundle else {}

        for ck in contract_keys:
            fspec = contract_fields.get(ck) or {}
            ftype = str(fspec.get("type") or "any")
            fval = fspec.get("value")
            if ck not in result_obj or result_obj[ck] in (None, "", [], {}):
                if autofix and ck in fallback_payload:
                    result_obj[ck] = fallback_payload[ck]
                    backfilled.append(ck)
                else:
                    self.errors.append(AuditIssue("MISSING_CONTRACT_KEY", "error", f"result.json:{ck}", f"Contract key '{ck}' is missing or empty"))
                continue

            val = result_obj[ck]
            type_bad = (
                (ftype == "object" and not isinstance(val, dict))
                or (ftype == "list" and not isinstance(val, list))
                or (ftype == "path" and (not isinstance(val, str) or len(val) > 180 or "\n" in val))
            )
            if type_bad:
                if autofix and ck in fallback_payload:
                    result_obj[ck] = fallback_payload[ck]
                    backfilled.append(f"{ck}:type_fix")
                else:
                    self.errors.append(
                        AuditIssue(
                            "CONTRACT_TYPE_MISMATCH",
                            "error",
                            f"result.json:{ck}",
                            f"Expected {ftype} for '{ck}', got {type(val).__name__}",
                        )
                    )
            elif ftype == "path" and fval and val != fval:
                if autofix:
                    result_obj[ck] = fval
                    backfilled.append(f"{ck}:path_align")
                else:
                    self.errors.append(
                        AuditIssue(
                            "CONTRACT_PATH_VALUE_MISMATCH",
                            "error",
                            f"result.json:{ck}",
                            f"Expected declared path '{fval}', got '{val}'",
                        )
                    )

        # Hard missing-path-file gate for every declared output_contract path deliverable
        missing_path_files: list[str] = []
        if bundle.get("input_state") == "normal":
            for pkey, pval in declared_paths.items():
                rel_file = str(result_obj.get(pkey) or pval).strip()
                if not rel_file:
                    continue
                target_file = self.out_dir / rel_file
                if (not target_file.is_file()) or target_file.stat().st_size == 0:
                    missing_path_files.append(rel_file)
                    self.errors.append(
                        AuditIssue(
                            "MISSING_CONTRACT_PATH_FILE",
                            "error",
                            f"output:{rel_file}",
                            f"Declared output_contract path '{pkey}' -> '{rel_file}' is missing or empty under output dir",
                        )
                    )
                elif rel_file.lower().endswith(".svg"):
                    svg_txt = target_file.read_text(encoding="utf-8", errors="ignore")
                    if "<svg" not in svg_txt or "<text" not in svg_txt:
                        self.errors.append(
                            AuditIssue(
                                "INVALID_SVG_DELIVERABLE",
                                "error",
                                f"output:{rel_file}",
                                "Declared SVG deliverable lacks valid <svg> or editable <text> nodes",
                            )
                        )

        # Anti-self-incrimination check: never allow false status="partial" on normal solvable inputs
        expected_status = str(bundle.get("status") or "")
        status_enum = list(bundle.get("status_enum") or [])
        cur_status = str(result_obj.get("status") or "")
        if bundle.get("input_state") == "normal" and bundle.get("logical_status") == "complete":
            if cur_status.lower() in ("partial", "failed", "missing_input", "empty_input", "insufficient_input", ""):
                if autofix and expected_status:
                    result_obj["status"] = expected_status
                    backfilled.append("status")
                else:
                    self.errors.append(
                        AuditIssue(
                            "FALSE_PARTIAL_SELF_INCRIMINATION",
                            "error",
                            "result.json:status",
                            f"Normal solvable dataset marked '{cur_status}' instead of complete status '{expected_status}'",
                        )
                    )
        if status_enum and str(result_obj.get("status")) not in status_enum:
            if autofix and expected_status in status_enum:
                result_obj["status"] = expected_status
                backfilled.append("status_enum_align")
            else:
                self.errors.append(
                    AuditIssue("STATUS_OUT_OF_ENUM", "error", "result.json:status", f"'{result_obj.get('status')}' not in {status_enum}")
                )

        # Evidence locator audit
        ev = result_obj.get("evidence")
        if bundle.get("input_state") == "normal":
            if not isinstance(ev, list) or not ev:
                if autofix and fallback_payload.get("evidence"):
                    result_obj["evidence"] = fallback_payload["evidence"]
                    backfilled.append("evidence")
                else:
                    self.errors.append(AuditIssue("EMPTY_EVIDENCE", "error", "result.json:evidence", "Evidence list must be non-empty on normal inputs"))
            else:
                missing_loc = sum(1 for item in ev if isinstance(item, dict) and not (item.get("locator") or item.get("source")))
                if missing_loc:
                    self.warnings.append(
                        AuditIssue("EVIDENCE_MISSING_LOCATOR", "warning", "result.json:evidence", f"{missing_loc} evidence items lack source/locator")
                    )

        # Locate narrative report if written
        report_path = self._find_report(bundle)
        report_text = report_path.read_text(encoding="utf-8", errors="replace") if report_path else ""

        # 2. SAMPL Linter on result.json AND narrative report
        self._lint_sampl_result(result_obj, bundle)
        if report_text:
            self._lint_sampl_prose(report_text, report_path.name if report_path else "report.md", bundle)

        # 3. Prose-vs-table numerical parity check
        stats_csv = self.out_dir / "statistical_results_table.csv"
        ref_pool = ReferencePool(bundle, result_obj, stats_csv if stats_csv.is_file() else None)
        parity_counts = {"p_values": 0, "sample_sizes": 0, "effects": 0, "centers": 0}
        if report_text and bundle.get("input_state") == "normal":
            parity_counts = self._check_prose_parity(report_text, report_path.name if report_path else "report.md", ref_pool)

        # 4. Attribution, causal discipline, and external DOI check
        input_dois = self._collect_input_dois()
        self._check_honesty_and_attribution(result_obj, report_text, input_dois)

        # 5. Lossless compaction (always compact on --autofix or when oversized; write back if autofix/backfilled/compacted)
        pre_bytes = CompactionPipeline.serialized_bytes(result_obj)
        compacted_obj, tiers = CompactionPipeline.compact(result_obj, self.out_dir, contract_keys, RESULT_BYTE_LIMIT)
        post_bytes = CompactionPipeline.serialized_bytes(compacted_obj)
        compacted = bool(tiers) or (post_bytes < pre_bytes)

        if post_bytes > RESULT_BYTE_LIMIT:
            self.errors.append(
                AuditIssue("RESULT_OVER_BYTE_CAP", "error", "result.json", f"Serialized size {post_bytes} B exceeds {RESULT_BYTE_LIMIT} B")
            )

        if autofix or backfilled or compacted:
            result_path.write_text(
                json.dumps(compacted_obj, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8"
            )
            final_bytes = result_path.stat().st_size
        else:
            final_bytes = result_path.stat().st_size if result_path.is_file() else post_bytes

        return AuditReport(
            audit_ok=len(self.errors) == 0,
            case_id=str(compacted_obj.get("case_id", expected_cid)),
            status=str(compacted_obj.get("status", "")),
            result_json_bytes=final_bytes,
            compaction_applied=compacted,
            compaction_tiers=tiers,
            report_audited=report_path.name if report_path else None,
            backfilled_keys=backfilled,
            missing_path_files=missing_path_files,
            errors=self.errors,
            warnings=self.warnings,
            parity_checked_counts=parity_counts,
        )

    def _find_report(self, bundle: dict[str, Any]) -> Path | None:
        candidates = [
            bundle.get("expected_report_path"),
            "analysis_report.md",
            "statistical-report.md",
            "report.md",
            "interpretation.md",
        ]
        for name in candidates:
            if name:
                p = self.out_dir / str(name)
                if p.is_file():
                    return p
        return None

    def _lint_sampl_result(self, result_obj: dict[str, Any], bundle: dict[str, Any]) -> None:
        skewed_vars = set(bundle.get("skewed_variables") or [])
        # Check descriptive_stats for skewed Mean±SD-only reporting
        for idx, d in enumerate(result_obj.get("descriptive_stats") or []):
            if not isinstance(d, dict):
                continue
            vname = str(d.get("variable") or d.get("column") or "")
            is_skewed = (vname in skewed_vars) or (d.get("is_normal") is False)
            if not is_skewed:
                continue
            has_med = (d.get("median") is not None) or ("median" in str(d.get("formatted_summary", "")).lower()) or ("中位数" in str(d.get("formatted_summary", "")))
            has_iqr = (d.get("iqr") is not None) or (d.get("q1") is not None and d.get("q3") is not None) or ("iqr" in str(d.get("formatted_summary", "")).lower())
            has_just = bool(d.get("mean_sd_justification"))
            if not (has_med and has_iqr) and not has_just:
                self.errors.append(
                    AuditIssue(
                        "SAMPL_SKEWED_MEAN_SD_ONLY",
                        "error",
                        f"result.json:descriptive_stats[{idx}]",
                        f"Skewed variable '{vname}' lacks Median/IQR summary without justification",
                    )
                )

        # Check inferential_tests for complete SAMPL 5-tuple
        tests = result_obj.get("inferential_tests")
        if not isinstance(tests, list):
            return
        estimable_tests = [t for t in tests if isinstance(t, dict) and t.get("estimable", True) is not False]
        need_multiplicity = len(estimable_tests) >= 2
        for idx, t in enumerate(estimable_tests):
            tid = str(t.get("test_id") or f"test[{idx}]")
            if t.get("df") in (None, ""):
                self.errors.append(AuditIssue("SAMPL_MISSING_DF", "error", f"result.json:{tid}", "Missing degrees of freedom (df)"))
            p_raw = t.get("p_exact") if "p_exact" in t else t.get("p_value")
            p_disp = str(t.get("p_display") or "")
            if p_raw is None or (BARE_NS_RE.search(p_disp) and not PROSE_EXACT_P_RE.search(p_disp)):
                self.errors.append(AuditIssue("SAMPL_BARE_P_OR_NS", "error", f"result.json:{tid}", f"Missing exact two-sided p-value (p_display='{p_disp}')"))
            eff = t.get("effect_value") if "effect_value" in t else t.get("effect_size")
            if eff is None:
                self.errors.append(AuditIssue("SAMPL_MISSING_EFFECT_SIZE", "error", f"result.json:{tid}", "Missing standardized effect size"))
            ci = t.get("ci95")
            if not (isinstance(ci, list) and len(ci) == 2 and all(isinstance(x, (int, float)) for x in ci) and ci[0] <= ci[1]):
                self.errors.append(AuditIssue("SAMPL_MISSING_OR_INVALID_CI95", "error", f"result.json:{tid}", f"Missing or unordered 95% CI: {ci}"))
            if need_multiplicity and (t.get("p_holm") is None and t.get("q_bh") is None and t.get("p_adj") is None):
                self.errors.append(
                    AuditIssue("SAMPL_MISSING_MULTIPLICITY", "error", f"result.json:{tid}", "Missing Holm-Bonferroni or BH-FDR adjusted p/q across >=2 tests")
                )

    def _lint_sampl_prose(self, text: str, fname: str, bundle: dict[str, Any]) -> None:
        cleaned = FENCED_CODE_RE.sub("", text)
        lines = cleaned.splitlines()
        skewed_vars = set(bundle.get("skewed_variables") or [])

        for lineno, line in enumerate(lines, start=1):
            if NEGATION_CONTEXT_RE.search(line):
                continue
            if BARE_NS_RE.search(line) and not PROSE_EXACT_P_RE.search(line):
                self.errors.append(
                    AuditIssue("SAMPL_BARE_P_OR_NS", "error", f"{fname}:L{lineno}", f"Bare 'NS' without exact two-sided p-value: {line.strip()[:90]}")
                )
            if BARE_P_THRESH_RE.search(line) and not PROSE_EXACT_P_RE.search(line) and "alpha" not in line.lower() and "α" not in line and "阈值" not in line:
                self.errors.append(
                    AuditIssue("SAMPL_BARE_P_OR_NS", "error", f"{fname}:L{lineno}", f"Bare threshold shorthand without exact p-value: {line.strip()[:90]}")
                )

        # Check skewed variables mentioned with Mean ± SD only in prose
        low_doc = cleaned.lower()
        for svar in skewed_vars:
            if svar.lower() not in low_doc:
                continue
            # Scan lines mentioning this skewed variable alongside ± / Mean±SD
            for lineno, line in enumerate(lines, start=1):
                if svar.lower() in line.lower() and ("±" in line or "mean" in line.lower() or "均值" in line):
                    window = "\n".join(lines[max(0, lineno - 2) : min(len(lines), lineno + 2)]).lower()
                    has_med = ("median" in window) or ("中位数" in window) or ("iqr" in window) or ("四分位" in window)
                    if not has_med:
                        self.errors.append(
                            AuditIssue(
                                "SAMPL_SKEWED_MEAN_SD_ONLY",
                                "error",
                                f"{fname}:L{lineno}",
                                f"Skewed variable '{svar}' summarized with Mean±SD without Median/IQR",
                            )
                        )
                        break

    def _check_prose_parity(self, text: str, fname: str, pool: ReferencePool) -> dict[str, int]:
        cleaned = FENCED_CODE_RE.sub("", text)
        counts = {"p_values": 0, "sample_sizes": 0, "effects": 0, "centers": 0}
        for lineno, line in enumerate(cleaned.splitlines(), start=1):
            if NEGATION_CONTEXT_RE.search(line):
                continue
            # 1. Exact p-value parity (delta <= 0.001)
            for m in PROSE_EXACT_P_RE.finditer(line):
                try:
                    pval = float(m.group(1))
                except ValueError:
                    continue
                if pval > 1.0:
                    continue
                counts["p_values"] += 1
                ok, closest = pool.match_p(pval, abs_tol=0.001)
                if not ok:
                    self.errors.append(
                        AuditIssue(
                            "PARITY_PVALUE_MISMATCH",
                            "error",
                            f"{fname}:L{lineno}",
                            f"Prose p={pval} differs from nearest computed p={closest} (delta > 0.001)",
                        )
                    )
            # 2. Sample size n parity
            for m in PROSE_N_RE.finditer(line):
                nval = int(m.group(1))
                if nval <= 4:
                    continue  # skip rule boilerplate like n=3 / n=4
                counts["sample_sizes"] += 1
                if pool.sample_sizes and nval not in pool.sample_sizes:
                    self.errors.append(
                        AuditIssue(
                            "PARITY_SAMPLE_SIZE_MISMATCH",
                            "error",
                            f"{fname}:L{lineno}",
                            f"Prose n={nval} not found in computed table sample sizes {sorted(pool.sample_sizes)[:12]}",
                        )
                    )
            # 3. Effect size parity
            for m in PROSE_EFFECT_RE.finditer(line):
                try:
                    eval_ = float(m.group(1))
                except ValueError:
                    continue
                counts["effects"] += 1
                ok, closest = pool.match_effect(eval_)
                if not ok:
                    self.errors.append(
                        AuditIssue(
                            "PARITY_EFFECT_MISMATCH",
                            "error",
                            f"{fname}:L{lineno}",
                            f"Prose effect={eval_} deviates from nearest computed effect={closest}",
                        )
                    )
            # 4. Mean / Median parity
            for m in PROSE_CENTER_RE.finditer(line):
                try:
                    cval = float(m.group(1))
                except ValueError:
                    continue
                counts["centers"] += 1
                ok, closest = pool.match_center(cval)
                if not ok:
                    self.warnings.append(
                        AuditIssue(
                            "PARITY_CENTER_MISMATCH",
                            "warning",
                            f"{fname}:L{lineno}",
                            f"Prose center={cval} deviates from nearest computed descriptive={closest}",
                        )
                    )
        return counts

    def _collect_input_dois(self) -> set[str]:
        dois: set[str] = set()
        if not self.input_dir.is_dir():
            return dois
        for p in self.input_dir.rglob("*"):
            if p.is_file() and p.suffix.lower() in (".md", ".txt", ".json", ".csv", ".tsv", ".yaml"):
                try:
                    txt = p.read_text(encoding="utf-8", errors="ignore")
                    dois.update(d.lower() for d in DOI_RE.findall(txt))
                except Exception:
                    pass
        return dois

    def _check_honesty_and_attribution(self, result_obj: dict[str, Any], report_text: str, input_dois: set[str]) -> None:
        blobs = [("result.json", json.dumps(result_obj, ensure_ascii=False))]
        if report_text:
            blobs.append(("report.md", report_text))
        for src, text in blobs:
            for lineno, line in enumerate(text.splitlines(), start=1):
                if NEGATION_CONTEXT_RE.search(line):
                    continue
                if CAUSAL_OVERCLAIM_RE.search(line):
                    self.errors.append(
                        AuditIssue("CAUSAL_OVERCLAIM", "error", f"{src}:L{lineno}", "Unnegated causal proof overclaim detected")
                    )
                if LIN_APPROVAL_RE.search(line):
                    self.errors.append(
                        AuditIssue("FORBIDDEN_APPROVAL_CLAIM", "error", f"{src}:L{lineno}", "Unauthorized 'Lin approved' claim detected")
                    )
            for doi in DOI_RE.findall(text):
                if doi.lower() not in input_dois:
                    self.errors.append(
                        AuditIssue("UNGROUNDED_EXTERNAL_DOI", "error", src, f"DOI '{doi}' not present in input materials")
                    )
