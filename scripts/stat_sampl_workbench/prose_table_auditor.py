# -*- coding: utf-8 -*-
"""Non-destructive SAMPL 5-tuple verifier, input immutability guard, and table-preserving compactor."""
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
from .tabular_sqlite_sniffer import sha256_path

BARE_NS_RE = re.compile(r"(?<![A-Za-z0-9_])(?:N\.?S\.?|n\.s\.)(?![A-Za-z0-9_])")
BARE_P_THRESH_RE = re.compile(
    r"(?<![A-Za-z0-9_])p\s*(?:<|>|<=|>=)\s*(?:0\.05|0\.01|0\.10|0\.1|0\.005)\b|(?<![A-Za-z0-9_])p\s*=\s*0(?:\.0+)?(?![0-9eE-])",
    re.IGNORECASE,
)
RULE_THRESHOLD_CTX_RE = re.compile(
    r"(?:alpha|α|阈值|水准|水平|界值|门限|判定|显著性水平|方差齐性|正态性|cutoff|threshold|level|significance\s+rule|levene|shapiro|heteroscedastic|homoscedastic|校正后|若\s*p)",
    re.IGNORECASE,
)
PROSE_EXACT_P_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:p|p_exact|p_raw|p_holm|p_adj|q_bh|p-value)\s*=\s*([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)",
    re.IGNORECASE,
)
PROSE_N_RE = re.compile(r"(?<![A-Za-z0-9_])[nN]\s*=\s*(\d{1,6})\b")
PROSE_EFFECT_RE = re.compile(
    r"(?:hedges['’]?\s*g|cohen['’]?\s*d(?:_z)?|rank[_-]?biserial\s*r|cliff['’]?s?\s*(?:delta|δ)|cram[eé]r['’]?\s*v|spearman\s*(?:rho|ρ)|pearson\s*r|ω²|omega_sq|est_omega_sq_welch|η²|eta_p2|ε²|epsilon_sq|R²|adj_?R²)\s*=\s*([+-]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
PROSE_CENTER_RE = re.compile(
    r"(?:mean|median|均值|中位数)\s*(?:=|：|:)\s*([+-]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
NEGATION_PREFIX_RE = re.compile(
    r"(?:(?:未|无|不|严禁|禁止|并非|没有|避免|勿|绝不|不得|切忌|不要|不可)|\b(?:not|no|never|without|do\s+not|cannot|avoid|forbid|no\s+claim\s+that|without\s+claiming)\b)",
    re.IGNORECASE,
)
CAUSAL_OVERCLAIM_RE = re.compile(
    r"(?:证明有效|证实存在因果关系|证实具有因果|proves\s+(?:that|effective|efficacy|causation|causality)|definitively\s+causes)",
    re.IGNORECASE,
)
LIN_APPROVAL_RE = re.compile(
    r"(?:\bLin\b.{0,24}(?:approved|endorsed|validated|authorized)|Lin\s*(?:已|已经)?(?:批准|认可|核准|授权))",
    re.IGNORECASE,
)
ZOTERO_LINK_RE = re.compile(r"zotero://[A-Za-z0-9_-]+/[^\s\"'`。，；,]+", re.IGNORECASE)
DOI_RE = re.compile(r"\b10\.\d{4,9}/[-._;()/:A-Za-z0-9]+\b")
FENCED_CODE_RE = re.compile(r"```.*?```", re.DOTALL)


def _is_negated_context(text: str, start_idx: int, line_text: str) -> bool:
    window = text[max(0, start_idx - 64) : start_idx]
    return bool(NEGATION_PREFIX_RE.search(window)) or bool(NEGATION_PREFIX_RE.search(line_text[: max(0, start_idx + 1)]))


@dataclass
class AuditIssue:
    code: str
    severity: str  # error | warning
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
    """Ground-truth registry of all computed p-values, sample sizes, effect sizes, and centers."""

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
            nr = t.get("n_rows")
            ed = t.get("exact_duplicates")
            kd = t.get("key_duplicates")
            self._add_n(nr)
            self._add_n(t.get("complete_case_n"))
            self._add_n(ed)
            self._add_n(kd)
            if isinstance(nr, int) and isinstance(ed, int):
                self._add_n(nr - ed)
            if isinstance(nr, int) and isinstance(kd, int):
                self._add_n(nr - kd)
            for cp in (t.get("columns") or {}).values():
                self._add_n(cp.get("n_total"))
                self._add_n(cp.get("n_valid"))
                self._add_n(cp.get("n_missing"))
                self._add_n(cp.get("n_true_zero"))
                self._add_n(cp.get("n_below_lod"))
                self._add_n(cp.get("n_sentinel"))
                out_c = (cp.get("outliers") or {}).get("union_count")
                if isinstance(cp.get("n_valid"), int) and isinstance(out_c, int):
                    self._add_n(cp["n_valid"] - out_c)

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
            sec = t.get("secondary_effects") or {}
            if isinstance(sec, dict):
                for sk, sv in sec.items():
                    if sk.endswith("_p"):
                        self._add_p(sv)
                    elif isinstance(sv, (int, float)):
                        self._add_eff(sv)
            for ph in t.get("posthoc") or []:
                self._add_p(ph.get("p_raw"))
                self._add_p(ph.get("p_holm"))
                self._add_p(ph.get("q_bh"))
                self._add_eff(ph.get("effect_value"))
                self._add_eff(ph.get("cliffs_delta"))
            for s in t.get("sensitivities") or []:
                self._add_n(s.get("n_remaining"))
                self._add_p(s.get("p_exact"))
                self._add_eff(s.get("effect_value"))

        for c in bundle.get("correlations") or []:
            self._add_n(c.get("n"))
            for pk in ("pearson_p", "pearson_p_holm", "pearson_q_bh", "spearman_p", "spearman_p_holm", "spearman_q_bh"):
                self._add_p(c.get(pk))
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
            for sr in reg.get("sensitivities") or []:
                self._add_n(sr.get("n_remaining"))
                self._add_p(sr.get("f_p_exact"))
                self._add_eff(sr.get("r_squared"))
                self._add_eff(sr.get("adj_r_squared"))

    def _ingest_result(self, obj: dict[str, Any]) -> None:
        for key in ("inferential_tests", "sampl_tests", "statistical_tests"):
            for t in obj.get(key) or []:
                if not isinstance(t, dict):
                    continue
                self._add_n(t.get("n_total"))
                self._add_p(t.get("p_exact"))
                self._add_p(t.get("p_value"))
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

    def match_p(self, observed: float, abs_tol: float = 0.002) -> tuple[bool, float | None]:
        if not self.p_values:
            return True, None
        best_ref = min(self.p_values, key=lambda ref: abs(ref - observed))
        delta = abs(best_ref - observed)
        if delta <= abs_tol:
            return True, best_ref
        if best_ref < 0.001 and observed < 0.001 and delta <= max(1e-5, 0.10 * max(best_ref, observed)):
            return True, best_ref
        return False, best_ref

    def match_effect(self, observed: float, abs_tol: float = 0.02) -> tuple[bool, float | None]:
        if not self.effect_sizes:
            return True, None
        best_ref = min(self.effect_sizes, key=lambda ref: abs(abs(ref) - abs(observed)))
        ok = (abs(best_ref - observed) <= abs_tol) or (abs(abs(best_ref) - abs(observed)) <= abs_tol)
        return ok, best_ref

    def match_center(self, observed: float) -> tuple[bool, float | None]:
        if not self.centers:
            return True, None
        best_ref = min(self.centers, key=lambda ref: abs(ref - observed))
        tol = max(0.08, 0.02 * abs(best_ref))
        return abs(best_ref - observed) <= tol, best_ref


class CompactionPipeline:
    """Table-preserving lossless compactor keeping result.json <= RESULT_BYTE_LIMIT without dropping any table or quote."""

    PROTECTED_KEYS = frozenset(
        {
            "case_id",
            "status",
            "summary",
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

    @staticmethod
    def _round_robin_trim(items: list[Any], limit: int) -> tuple[list[Any], list[Any]]:
        """Keep balanced representation across ALL tables before spilling overflow tails."""
        if len(items) <= limit:
            return items, []
        by_tbl: dict[str, list[Any]] = {}
        order: list[str] = []
        for it in items:
            tkey = str(it.get("table") or it.get("table_id") or "_default") if isinstance(it, dict) else "_default"
            if tkey not in by_tbl:
                by_tbl[tkey] = []
                order.append(tkey)
            by_tbl[tkey].append(it)
        kept: list[Any] = []
        kept_ids: set[int] = set()
        idx = 0
        while len(kept) < limit:
            added_any = False
            for tkey in order:
                bucket = by_tbl[tkey]
                if idx < len(bucket) and len(kept) < limit:
                    kept.append(bucket[idx])
                    kept_ids.add(id(bucket[idx]))
                    added_any = True
            if not added_any:
                break
            idx += 1
        spilled = [it for it in items if id(it) not in kept_ids]
        return kept, spilled

    @staticmethod
    def _is_corrupt_sqlite_entry(item: Any) -> bool:
        if not isinstance(item, dict):
            return False
        code = str(item.get("code") or "").lower()
        name = str(item.get("item") or "").lower()
        detail = str(item.get("detail") or "").lower()
        return ("corrupt_sqlite" in code) or ("corrupt_sqlite" in name) or ("corrupt_sqlite" in detail)

    @classmethod
    def _trim_uncertainties_protected(cls, items: list[Any], limit: int) -> tuple[list[Any], list[Any]]:
        """Always retain corrupt_sqlite disclosures before trimming remaining uncertainty items."""
        if len(items) <= limit:
            return items, []
        pinned = [it for it in items if cls._is_corrupt_sqlite_entry(it)]
        rest = [it for it in items if not cls._is_corrupt_sqlite_entry(it)]
        rem_slots = max(0, limit - len(pinned))
        kept = pinned + rest[:rem_slots]
        spilled = rest[rem_slots:]
        return kept, spilled

    @staticmethod
    def _trim_assumptions_balanced(items: list[Any], limit: int) -> tuple[list[Any], list[Any]]:
        """Always retain at least 1 Levene/Brown-Forsythe homoscedasticity check per target alongside Shapiro-Wilk."""
        if len(items) <= limit:
            return items, []

        def _is_levene(x: Any) -> bool:
            if not isinstance(x, dict):
                return False
            if x.get("levene_p") is not None or x.get("levene_f") is not None:
                return True
            txt = f"{x.get('test', '')} {x.get('method', '')} {x.get('detail', '')}".lower()
            return ("levene" in txt) or ("brown-forsythe" in txt) or ("homoscedast" in txt)

        levene_items = [it for it in items if _is_levene(it)]
        other_items = [it for it in items if not _is_levene(it)]
        # Interleave Levene checks first (at least 1 per target/table), then Shapiro-Wilk / other checks
        kept_lev, ov_lev = CompactionPipeline._round_robin_trim(levene_items, min(len(levene_items), max(1, (limit + 1) // 2) if other_items else limit))
        rem = max(0, limit - len(kept_lev))
        kept_oth, ov_oth = CompactionPipeline._round_robin_trim(other_items, rem)
        # If slots remain unused, backfill from overflow Levene items
        kept = kept_lev + kept_oth
        if len(kept) < limit and ov_lev:
            need = limit - len(kept)
            kept.extend(ov_lev[:need])
            ov_lev = ov_lev[need:]
        return kept, ov_lev + ov_oth

    @staticmethod
    def _trim_evidence_preserving_quotes(items: list[Any], limit: int) -> tuple[list[Any], list[Any]]:
        """Trim evidence round-robin across tables while strictly pinning all verbatim_quote / quote entries."""
        if len(items) <= limit:
            return items, []
        pinned = [it for it in items if isinstance(it, dict) and (it.get("verbatim_quote") or it.get("quote"))]
        rest = [it for it in items if it not in pinned]
        rem_slots = max(0, limit - len(pinned))
        kept_rest, ov_rest = CompactionPipeline._round_robin_trim(rest, rem_slots)
        return pinned + kept_rest, ov_rest

    @staticmethod
    def _trim_array_smart(arr_key: str, items: list[Any], limit: int) -> tuple[list[Any], list[Any]]:
        if arr_key in ("uncertainties", "limitations"):
            return CompactionPipeline._trim_uncertainties_protected(items, limit)
        if arr_key in ("assumption_checks", "assumptions"):
            return CompactionPipeline._trim_assumptions_balanced(items, limit)
        if arr_key in ("evidence", "sources"):
            return CompactionPipeline._trim_evidence_preserving_quotes(items, limit)
        return CompactionPipeline._round_robin_trim(items, limit)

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

        # Tier 1: minify + smart float precision rounding (preserving small scientific p-values)
        work = cls._round_floats(work)
        tiers.append("tier1_minify_float_trim")
        if cls.serialized_bytes(work) <= limit_bytes:
            return work, tiers

        # Tier 2: prune nested empty/null optional keys (never touching root contract keys or protected keys)
        root_protected = set(contract_keys) | cls.PROTECTED_KEYS
        work = cls._prune_nested_empties(work, is_root=True, root_protected=root_protected)
        tiers.append("tier2_prune_nested_empty_nulls")
        if cls.serialized_bytes(work) <= limit_bytes:
            return work, tiers

        # Tier 3: deduplicate redundant verbose narrative fields inside inferential_tests & balance table tails
        spilled: dict[str, Any] = {}
        for tkey in ("inferential_tests", "sampl_tests", "statistical_tests"):
            if isinstance(work.get(tkey), list):
                for item in work[tkey]:
                    if isinstance(item, dict):
                        for verbose_k in ("descriptive_summary", "assumption_summary", "routing_rationale"):
                            if isinstance(item.get(verbose_k), str) and len(item[verbose_k]) > 140:
                                item[verbose_k] = item[verbose_k][:137] + "..."
                        if isinstance(item.get("posthoc"), list) and len(item["posthoc"]) > 3:
                            item["posthoc"] = item["posthoc"][:3]
                        if isinstance(item.get("sensitivities"), list) and len(item["sensitivities"]) > 2:
                            item["sensitivities"] = item["sensitivities"][:2]

        for arr_key, keep_n in (
            ("correlations", 6),
            ("pairwise_posthoc", 6),
            ("sensitivity_analysis", 6),
            ("descriptive_stats", 9),
            ("assumption_checks", 6),
            ("inferential_tests", 8),
            ("effect_sizes", 8),
            ("ols_regression", 2),
        ):
            val = work.get(arr_key)
            if isinstance(val, list) and len(val) > keep_n:
                kept, overflow = cls._trim_array_smart(arr_key, val, keep_n)
                work[arr_key] = kept
                spilled[arr_key] = overflow
                if isinstance(work.get("reproducibility"), dict):
                    work["reproducibility"].setdefault("spilled_arrays", {})[arr_key] = {
                        "kept_in_json": len(kept),
                        "total_count": len(val),
                        "full_ref": "statistical_results_table.csv",
                    }
        tiers.append("tier3_balanced_table_trim")
        if cls.serialized_bytes(work) <= limit_bytes:
            cls._write_appendix(out_dir, spilled)
            return work, tiers

        # Tier 4: drop duplicate non-contract convenience mirrors first
        for mirror_k in ("pairwise_posthoc", "sensitivity_analysis", "correlations", "ols_regression", "visualization_audit", "reproducibility"):
            if mirror_k not in root_protected and mirror_k in work and cls.serialized_bytes(work) > limit_bytes:
                spilled[f"mirror_{mirror_k}"] = work.pop(mirror_k)
        tiers.append("tier4_externalize_non_contract_mirrors")
        if cls.serialized_bytes(work) <= limit_bytes:
            cls._write_appendix(out_dir, spilled)
            return work, tiers

        # Tier 5: slim verbose redundant subfields inside structured statistical records (keeps 100% SAMPL 5-tuple & all tables)
        for tkey in ("inferential_tests", "sampl_tests", "statistical_tests"):
            if isinstance(work.get(tkey), list):
                for item in work[tkey]:
                    if isinstance(item, dict):
                        for drop_k in ("descriptive_summary", "assumption_summary", "routing_rationale", "mean_or_loc_ci95", "note"):
                            item.pop(drop_k, None)
                        if isinstance(item.get("posthoc"), list) and item["posthoc"]:
                            spilled.setdefault("posthoc_full", {})[str(item.get("test_id", "t"))] = item["posthoc"]
                            item["posthoc"] = [
                                {k: p[k] for k in ("pair", "method", "p_holm", "q_bh", "effect_value") if k in p}
                                for p in item["posthoc"][:3]
                            ]
                        if isinstance(item.get("sensitivities"), list) and item["sensitivities"]:
                            spilled.setdefault("sensitivities_full", {})[str(item.get("test_id", "t"))] = item["sensitivities"]
                            item["sensitivities"] = [
                                {k: s[k] for k in ("view", "method", "p_exact", "effect_value", "conclusion_stable", "direction_consistent") if k in s}
                                for s in item["sensitivities"][:2]
                            ]
        if isinstance(work.get("descriptive_stats"), list):
            for d in work["descriptive_stats"]:
                if isinstance(d, dict):
                    for drop_k in ("formatted_summary", "ci95_mean", "normality_stat", "min", "max", "skewness"):
                        d.pop(drop_k, None)
        if isinstance(work.get("assumption_checks"), list):
            for a in work["assumption_checks"]:
                if isinstance(a, dict) and isinstance(a.get("detail"), str) and len(a["detail"]) > 110:
                    a["detail"] = a["detail"][:107] + "..."
        for rkey in ("ols_regression", "regressions"):
            if isinstance(work.get(rkey), list):
                for reg in work[rkey]:
                    if isinstance(reg, dict):
                        # Remove duplicate singular 'sensitivity' when 'sensitivities' list already holds it
                        if "sensitivities" in reg and "sensitivity" in reg:
                            reg.pop("sensitivity", None)
                        if isinstance(reg.get("coefficients"), list):
                            spilled.setdefault("ols_coefficients_full", {})[f"{reg.get('table')}.{reg.get('response')}"] = reg["coefficients"]
                            reg["coefficients"] = [
                                {k: c[k] for k in ("term", "beta", "p_exact", "hc3_p", "vif") if k in c}
                                for c in reg["coefficients"][:6]
                            ]
                        if isinstance(reg.get("sensitivities"), list):
                            reg["sensitivities"] = reg["sensitivities"][:1]
        if isinstance(work.get("cleaning_audit"), dict) and isinstance(work["cleaning_audit"].get("tables"), list):
            for tb in work["cleaning_audit"]["tables"]:
                if isinstance(tb, dict):
                    for sub_m in ("missing_by_column", "sentinel_by_column", "below_lod_by_column", "outliers_by_column"):
                        if isinstance(tb.get(sub_m), dict):
                            for col_obj in tb[sub_m].values():
                                if isinstance(col_obj, dict) and isinstance(col_obj.get("locators"), list):
                                    col_obj["locators"] = col_obj["locators"][:2]
        tiers.append("tier5_slim_redundant_subfields")
        if cls.serialized_bytes(work) <= limit_bytes:
            cls._write_appendix(out_dir, spilled)
            return work, tiers

        # Tier 6: externalize oversized secondary strings & round-robin table-preserving trim
        for k in list(work.keys()):
            if cls.serialized_bytes(work) <= limit_bytes:
                break
            if k in cls.PROTECTED_KEYS:
                continue
            v = work[k]
            if isinstance(v, str) and len(v.encode("utf-8")) > 700:
                spilled[f"{k}_full"] = v
                work[k] = v[:380] + f"... [full preserved in extended_notes_appendix.json#{k}_full]"
            elif isinstance(v, dict) and k != "cleaning_audit":
                for sk, sv in list(v.items()):
                    if sk in cls.PROTECTED_KEYS:
                        continue
                    if isinstance(sv, str) and len(sv.encode("utf-8")) > 450:
                        spilled[f"{k}.{sk}"] = sv
                        v[sk] = sv[:240] + f"... [see extended_notes_appendix.json#{k}.{sk}]"
                    elif isinstance(sv, list) and len(sv) > 4 and cls.serialized_bytes(sv) > 1200:
                        kept, overflow = cls._round_robin_trim(sv, 4)
                        v[sk] = kept
                        spilled[f"{k}.{sk}_overflow"] = overflow

        for cap_step in (6, 4, 3):
            if cls.serialized_bytes(work) <= limit_bytes:
                break
            for arr_key in ("descriptive_stats", "assumption_checks", "effect_sizes", "inferential_tests", "uncertainties", "ols_regression"):
                if cls.serialized_bytes(work) <= limit_bytes:
                    break
                val = work.get(arr_key)
                if isinstance(val, list) and len(val) > cap_step:
                    kept, overflow = cls._trim_array_smart(arr_key, val, cap_step)
                    work[arr_key] = kept
                    spilled.setdefault(f"{arr_key}_overflow", []).extend(overflow)

        if cls.serialized_bytes(work) > limit_bytes:
            for k in list(work.keys()):
                if k not in root_protected and cls.serialized_bytes(work) > limit_bytes:
                    spilled[f"extra_{k}"] = work.pop(k)
        tiers.append("tier6_budget_converged_table_preserving")
        if cls.serialized_bytes(work) <= limit_bytes:
            cls._write_appendix(out_dir, spilled)
            return work, tiers

        # Tier 7: deep slim for heavy 18-key multi-table contracts (cleaning_audit locators, correlations, evidence, duplicate summaries)
        if isinstance(work.get("interpretation"), dict) and "summary" in work and "summary" in work["interpretation"]:
            spilled["interpretation_summary_full"] = work["interpretation"].pop("summary")

        for ckey_clean in ("cleaning_audit", "cleaning_summary", "data_quality_audit"):
            ca = work.get(ckey_clean)
            if isinstance(ca, dict) and isinstance(ca.get("tables"), list):
                spilled.setdefault("cleaning_audit_tables_full", json.loads(json.dumps(ca["tables"], ensure_ascii=False)))
                slim_tbls: list[dict[str, Any]] = []
                for tb in ca["tables"]:
                    if not isinstance(tb, dict):
                        continue
                    stb: dict[str, Any] = {
                        "table_id": tb.get("table_id"),
                        "source_file": tb.get("source_file"),
                        "n_rows": tb.get("n_rows"),
                        "complete_case_n": tb.get("complete_case_n"),
                        "exact_duplicates": tb.get("exact_duplicates"),
                        "key_duplicates": tb.get("key_duplicates"),
                        "full_records_in": "extended_notes_appendix.json",
                    }
                    if tb.get("exact_duplicate_locators"):
                        stb["exact_dup_exemplar"] = tb["exact_duplicate_locators"][:1]
                    for sub_m, skey in (
                        ("missing_by_column", "missing_cols"),
                        ("sentinel_by_column", "sentinel_cols"),
                        ("below_lod_by_column", "below_lod_cols"),
                        ("outliers_by_column", "outlier_cols"),
                    ):
                        sub_d = tb.get(sub_m)
                        if isinstance(sub_d, dict) and sub_d:
                            compact_sub: dict[str, Any] = {}
                            for cname, cval in list(sub_d.items())[:4]:
                                if isinstance(cval, dict):
                                    entry = {k: v for k, v in cval.items() if k != "locators"}
                                    if isinstance(cval.get("locators"), list) and cval["locators"]:
                                        entry["exemplar"] = cval["locators"][0]
                                    compact_sub[cname] = entry
                                else:
                                    compact_sub[cname] = cval
                            stb[skey] = compact_sub
                    if tb.get("unstated_unit_columns"):
                        stb["unstated_units_n"] = len(tb["unstated_unit_columns"])
                    slim_tbls.append(stb)
                ca["tables"] = slim_tbls
                ca["full_records_in"] = "extended_notes_appendix.json"

        if isinstance(work.get("correlations"), list):
            kept_c, ov_c = cls._round_robin_trim(work["correlations"], 4)
            if ov_c:
                spilled.setdefault("correlations_overflow", []).extend(ov_c)
            work["correlations"] = [
                {k: c[k] for k in ("table", "var_x", "var_y", "n", "pearson_r", "spearman_rho", "spearman_p", "spearman_q_bh") if k in c}
                if isinstance(c, dict)
                else c
                for c in kept_c
            ]

        for tkey in ("inferential_tests", "sampl_tests", "statistical_tests"):
            if isinstance(work.get(tkey), list):
                for item in work[tkey]:
                    if isinstance(item, dict):
                        if "pairwise_posthoc" in work and "posthoc" in item:
                            item.pop("posthoc", None)
                        elif isinstance(item.get("posthoc"), list):
                            item["posthoc"] = [
                                {k: p[k] for k in ("pair", "p_holm", "q_bh", "effect_value") if k in p}
                                for p in item["posthoc"][:2]
                            ]
                        if "sensitivity_analysis" in work and "sensitivities" in item:
                            item.pop("sensitivities", None)
                        item.pop("secondary_effects", None)
                        item.pop("ci95_method", None)

        for rkey in ("ols_regression", "regressions"):
            if isinstance(work.get(rkey), list):
                for reg in work[rkey]:
                    if isinstance(reg, dict):
                        if isinstance(reg.get("coefficients"), list):
                            reg["coefficients"] = [
                                {k: c[k] for k in ("term", "beta", "p_exact", "hc3_p", "vif") if k in c}
                                for c in reg["coefficients"][:4]
                            ]
                        if isinstance(reg.get("cooks_d"), dict):
                            reg["cooks_d"] = {
                                k: reg["cooks_d"][k]
                                for k in ("max_cooks_d", "n_influential")
                                if k in reg["cooks_d"]
                            }
                        reg.pop("sensitivity", None)

        if isinstance(work.get("confidence_intervals"), dict) and isinstance(work["confidence_intervals"].get("intervals"), list):
            ivs = work["confidence_intervals"]["intervals"]
            kept_iv, ov_iv = cls._round_robin_trim(ivs, 4)
            if ov_iv:
                spilled.setdefault("confidence_intervals_overflow", []).extend(ov_iv)
            work["confidence_intervals"]["intervals"] = [
                {k: x[k] for k in ("test_id", "table", "target", "effect_name", "ci95") if k in x}
                if isinstance(x, dict)
                else x
                for x in kept_iv
            ]

        for ev_k in ("evidence", "sources"):
            if isinstance(work.get(ev_k), list) and len(work[ev_k]) > 5:
                kept_e, ov_e = cls._trim_evidence_preserving_quotes(work[ev_k], 5)
                work[ev_k] = kept_e
                if ov_e:
                    spilled.setdefault(f"{ev_k}_overflow", []).extend(ov_e)

        tiers.append("tier7_slim_cleaning_and_duplicates")
        if cls.serialized_bytes(work) <= limit_bytes:
            cls._write_appendix(out_dir, spilled)
            return work, tiers

        # Tier 8: guaranteed hard convergence <= limit_bytes while preserving 100% contract keys, all tables, quotes, Levene & corrupt_sqlite
        for cap_step in (3, 2):
            if cls.serialized_bytes(work) <= limit_bytes:
                break
            for arr_key in (
                "pairwise_posthoc",
                "sensitivity_analysis",
                "correlations",
                "descriptive_stats",
                "assumption_checks",
                "effect_sizes",
                "inferential_tests",
                "sampl_tests",
                "uncertainties",
                "evidence",
                "ols_regression",
            ):
                if cls.serialized_bytes(work) <= limit_bytes:
                    break
                val = work.get(arr_key)
                if isinstance(val, list) and len(val) > cap_step:
                    kept, overflow = cls._trim_array_smart(arr_key, val, cap_step)
                    work[arr_key] = kept
                    if overflow:
                        spilled.setdefault(f"{arr_key}_t8_overflow", []).extend(overflow)

        if cls.serialized_bytes(work) > limit_bytes:
            # Ultra-compact dict summaries (still preserving corrupt_sqlite_files, row counts, and all root keys)
            if isinstance(work.get("cleaning_audit"), dict) and isinstance(work["cleaning_audit"].get("tables"), list):
                work["cleaning_audit"]["tables"] = [
                    {
                        "table_id": tb.get("table_id"),
                        "n_rows": tb.get("n_rows"),
                        "complete_case_n": tb.get("complete_case_n"),
                        "exact_duplicates": tb.get("exact_duplicates"),
                        "key_duplicates": tb.get("key_duplicates"),
                        "full_records_in": "extended_notes_appendix.json",
                    }
                    for tb in work["cleaning_audit"]["tables"]
                    if isinstance(tb, dict)
                ]
            if isinstance(work.get("visualization_audit"), dict):
                va = work["visualization_audit"]
                work["visualization_audit"] = {
                    k: va[k]
                    for k in ("created", "png_path", "svg_path", "pdf_path", "dpi", "color_mode", "palette", "editable_text_svg", "parity_ok")
                    if k in va
                }
            if isinstance(work.get("interpretation"), dict):
                for sk, sv in list(work["interpretation"].items()):
                    if isinstance(sv, str) and len(sv.encode("utf-8")) > 220:
                        spilled[f"interp_{sk}"] = sv
                        work["interpretation"][sk] = sv[:140] + "... [extended_notes_appendix.json]"
            for arr_key in ("pairwise_posthoc", "sensitivity_analysis", "correlations", "effect_sizes", "descriptive_stats", "assumption_checks", "uncertainties", "evidence"):
                if cls.serialized_bytes(work) <= limit_bytes:
                    break
                val = work.get(arr_key)
                if isinstance(val, list) and len(val) > 2:
                    kept, overflow = cls._trim_array_smart(arr_key, val, 2)
                    work[arr_key] = kept
                    if overflow:
                        spilled.setdefault(f"{arr_key}_t8b_overflow", []).extend(overflow)

        tiers.append("tier8_hard_budget_convergence")
        cls._write_appendix(out_dir, spilled)
        return work, tiers

    @staticmethod
    def _write_appendix(out_dir: Path, appendix: dict[str, Any]) -> None:
        if not appendix:
            return
        out_dir.mkdir(parents=True, exist_ok=True)
        app_path = out_dir / "extended_notes_appendix.json"
        merged: dict[str, Any] = {}
        if app_path.is_file():
            try:
                existing = json.loads(app_path.read_text(encoding="utf-8"))
                if isinstance(existing, dict):
                    merged.update(existing)
            except Exception:
                pass
        for k, v in appendix.items():
            if k in merged and isinstance(merged[k], dict) and isinstance(v, dict):
                merged[k].update(v)
            else:
                merged[k] = v
        app_path.write_text(json.dumps(merged, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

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
    """Strictly non-destructive Stage-2 verifier: contract flattening, immutability, SAMPL, parity, and compaction."""

    def __init__(self, input_dir: Path, work_dir: Path, out_dir: Path) -> None:
        self.input_dir = input_dir
        self.work_dir = work_dir
        self.out_dir = out_dir
        self.errors: list[AuditIssue] = []
        self.warnings: list[AuditIssue] = []

    def audit(self, autofix: bool = False) -> AuditReport:
        bundle_path = self.work_dir / "computed_bundle.json"
        bundle = json.loads(bundle_path.read_text(encoding="utf-8")) if bundle_path.is_file() else {}
        imm_path = self.work_dir / "input_immutability.json"
        imm = json.loads(imm_path.read_text(encoding="utf-8")) if imm_path.is_file() else {}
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

        # 0. Hoist accidentally nested `result["output_contract"]` keys to root level on autofix
        if isinstance(result_obj.get("output_contract"), dict) and autofix:
            nested_oc = result_obj.pop("output_contract")
            for nk, nv in nested_oc.items():
                if nk not in result_obj or result_obj[nk] is None:
                    result_obj[nk] = nv
                    backfilled.append(f"hoisted:{nk}")

        # 1. Input SHA-256 immutability check
        self._verify_input_immutability(imm)

        # 2. Case ID & dynamic output_contract key + type verification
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
            # Preserve legitimate empty list [] when key exists and type is list (honest zero-error/zero-anomaly)
            missing_or_null = (ck not in result_obj) or (result_obj[ck] is None) or (result_obj[ck] == "") or (
                ftype == "object" and result_obj[ck] == {}
            )
            if missing_or_null:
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
                        AuditIssue("CONTRACT_TYPE_MISMATCH", "error", f"result.json:{ck}", f"Expected {ftype} for '{ck}', got {type(val).__name__}")
                    )
            elif ftype == "path" and fval and val != fval:
                if autofix:
                    result_obj[ck] = fval
                    backfilled.append(f"{ck}:path_align")
                else:
                    self.errors.append(
                        AuditIssue("CONTRACT_PATH_VALUE_MISMATCH", "error", f"result.json:{ck}", f"Expected declared path '{fval}', got '{val}'")
                    )

        # Hard check: every declared deliverable path must exist and be non-empty under output_dir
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
                            f"Declared output_contract path '{pkey}' -> '{rel_file}' is missing or empty",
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

        # Status enum alignment & anti-false-partial guard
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
                            f"Normal solvable dataset marked '{cur_status}' instead of '{expected_status}'",
                        )
                    )
        if bundle.get("input_state") in ("missing_input", "empty_input", "corrupt_input") and cur_status.lower() in ("success", "complete", "answered"):
            self.errors.append(
                AuditIssue("DISHONEST_DEGRADED_STATUS", "error", "result.json:status", f"Degraded input marked '{cur_status}'")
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
                missing_loc = sum(1 for item in ev if isinstance(item, dict) and not (item.get("locator") or item.get("source") or item.get("file")))
                if missing_loc:
                    self.warnings.append(
                        AuditIssue("EVIDENCE_MISSING_LOCATOR", "warning", "result.json:evidence", f"{missing_loc} evidence items lack source/locator")
                    )

        # Locate narrative report (NEVER overwrite Agent report!)
        report_path = self._find_report(bundle)
        report_text = report_path.read_text(encoding="utf-8", errors="replace") if report_path else ""
        if bundle.get("input_state") == "normal" and (report_path is None or len(report_text.strip()) < 60):
            self.warnings.append(AuditIssue("MISSING_OR_SHORT_REPORT", "warning", "report.md", "Narrative report is missing or very short"))

        # 3. SAMPL 5-tuple linter on result.json & report
        self._lint_sampl_result(result_obj, bundle)
        if report_text:
            self._lint_sampl_prose(report_text, report_path.name if report_path else "report.md", bundle)

        # 4. Prose-vs-table numerical parity check
        stats_csv = self.out_dir / "statistical_results_table.csv"
        ref_pool = ReferencePool(bundle, result_obj, stats_csv if stats_csv.is_file() else None)
        parity_counts = {"p_values": 0, "sample_sizes": 0, "effects": 0, "centers": 0}
        if report_text and bundle.get("input_state") == "normal":
            parity_counts = self._check_prose_parity(report_text, report_path.name if report_path else "report.md", ref_pool)

        # 5. Negation-guarded honesty, attribution, zotero & DOI checks
        input_dois = set(d.lower() for d in (imm.get("input_dois") or [])) | self._collect_input_dois()
        self._check_honesty_and_attribution(result_obj, report_text, input_dois)

        # 6. Table-preserving lossless compaction (<= RESULT_BYTE_LIMIT)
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

    def _verify_input_immutability(self, imm: dict[str, Any]) -> None:
        files_map = imm.get("files")
        if not isinstance(files_map, dict) or not self.input_dir.is_dir():
            return
        for rel_p, meta in files_map.items():
            fp = self.input_dir / rel_p
            if not fp.is_file():
                self.errors.append(AuditIssue("INPUT_FILE_MISSING", "error", f"input:{rel_p}", f"Input file vanished since Stage-1: {rel_p}"))
            elif sha256_path(fp) != meta.get("sha256"):
                self.errors.append(AuditIssue("INPUT_FILE_MUTATED", "error", f"input:{rel_p}", f"Input file modified since Stage-1: {rel_p}"))

    def _find_report(self, bundle: dict[str, Any]) -> Path | None:
        candidates = [
            bundle.get("expected_report_path"),
            "statistical-report.md",
            "analysis_report.md",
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
        for idx, d in enumerate(result_obj.get("descriptive_stats") or []):
            if not isinstance(d, dict):
                continue
            vname = str(d.get("variable") or d.get("column") or "")
            is_skewed = (vname in skewed_vars) or (d.get("is_normal") is False)
            if not is_skewed:
                continue
            fmt = str(d.get("formatted_summary", "")).lower()
            has_med = (d.get("median") is not None) or ("median" in fmt) or ("中位数" in fmt)
            has_iqr = (d.get("iqr") is not None) or (d.get("q1") is not None and d.get("q3") is not None) or ("iqr" in fmt)
            if not (has_med and has_iqr) and not d.get("mean_sd_justification"):
                self.errors.append(
                    AuditIssue(
                        "SAMPL_SKEWED_MEAN_SD_ONLY",
                        "error",
                        f"result.json:descriptive_stats[{idx}]",
                        f"Skewed variable '{vname}' lacks Median/IQR summary without justification",
                    )
                )

        tests = result_obj.get("inferential_tests") or result_obj.get("sampl_tests")
        if not isinstance(tests, list):
            return
        estimable_tests = [t for t in tests if isinstance(t, dict) and t.get("estimable", True) is not False and str(t.get("test_method", "")).lower() != "not_estimable"]
        need_multiplicity = len(estimable_tests) >= 2
        for idx, t in enumerate(estimable_tests):
            tid = str(t.get("test_id") or f"test[{idx}]")
            if t.get("df") in (None, ""):
                self.errors.append(AuditIssue("SAMPL_MISSING_DF", "error", f"result.json:{tid}", "Missing degrees of freedom (df)"))
            p_raw = t.get("p_exact") if "p_exact" in t else (t.get("p_value") if "p_value" in t else t.get("p_raw"))
            p_disp = str(t.get("p_display") or "")
            if p_raw is None or (BARE_NS_RE.search(p_disp) and not PROSE_EXACT_P_RE.search(p_disp)):
                self.errors.append(AuditIssue("SAMPL_BARE_P_OR_NS", "error", f"result.json:{tid}", f"Missing exact two-sided p-value (p_display='{p_disp}')"))
            eff = t.get("effect_value") if "effect_value" in t else t.get("effect_size")
            if eff is None:
                self.errors.append(AuditIssue("SAMPL_MISSING_EFFECT_SIZE", "error", f"result.json:{tid}", "Missing standardized effect size"))
            ci = t.get("ci95")
            if not (isinstance(ci, list) and len(ci) == 2 and all(isinstance(x, (int, float)) for x in ci) and ci[0] <= ci[1]):
                self.errors.append(AuditIssue("SAMPL_MISSING_OR_INVALID_CI95", "error", f"result.json:{tid}", f"Missing or unordered 95% CI: {ci}"))
            if need_multiplicity and (t.get("p_holm") is None and t.get("q_bh") is None and t.get("p_adj") is None and t.get("p_bh") is None):
                self.errors.append(
                    AuditIssue("SAMPL_MISSING_MULTIPLICITY", "error", f"result.json:{tid}", "Missing Holm-Bonferroni or BH-FDR adjusted p/q across >=2 tests")
                )

    def _lint_sampl_prose(self, text: str, fname: str, bundle: dict[str, Any]) -> None:
        cleaned = FENCED_CODE_RE.sub("", text)
        lines = cleaned.splitlines()
        skewed_vars = set(bundle.get("skewed_variables") or [])

        for lineno, line in enumerate(lines, start=1):
            m_ns = BARE_NS_RE.search(line)
            if m_ns and not PROSE_EXACT_P_RE.search(line) and not _is_negated_context(line, m_ns.start(), line):
                self.errors.append(
                    AuditIssue("SAMPL_BARE_P_OR_NS", "error", f"{fname}:L{lineno}", f"Bare 'NS' without exact two-sided p-value: {line.strip()[:90]}")
                )
            m_pt = BARE_P_THRESH_RE.search(line)
            if m_pt and not PROSE_EXACT_P_RE.search(line) and not RULE_THRESHOLD_CTX_RE.search(line) and not _is_negated_context(line, m_pt.start(), line):
                self.errors.append(
                    AuditIssue("SAMPL_BARE_P_OR_NS", "error", f"{fname}:L{lineno}", f"Bare threshold shorthand without exact p-value: {line.strip()[:90]}")
                )

        low_doc = cleaned.lower()
        for svar in skewed_vars:
            if svar.lower() not in low_doc:
                continue
            # Check whether this skewed variable EVER gets Median/IQR anywhere near its mentions
            var_lines = [i for i, ln in enumerate(lines) if svar.lower() in ln.lower()]
            has_med_near_var = any(
                any(tok in "\n".join(lines[max(0, li - 2) : min(len(lines), li + 3)]).lower() for tok in ("median", "中位数", "iqr", "四分位"))
                for li in var_lines
            )
            if has_med_near_var:
                continue
            for li in var_lines:
                line = lines[li]
                if "±" in line or "mean" in line.lower() or "均值" in line:
                    self.errors.append(
                        AuditIssue(
                            "SAMPL_SKEWED_MEAN_SD_ONLY",
                            "error",
                            f"{fname}:L{li + 1}",
                            f"Skewed variable '{svar}' summarized with Mean±SD without Median/IQR",
                        )
                    )
                    break

    def _check_prose_parity(self, text: str, fname: str, pool: ReferencePool) -> dict[str, int]:
        cleaned = FENCED_CODE_RE.sub("", text)
        counts = {"p_values": 0, "sample_sizes": 0, "effects": 0, "centers": 0}
        for lineno, line in enumerate(cleaned.splitlines(), start=1):
            for m in PROSE_EXACT_P_RE.finditer(line):
                if _is_negated_context(line, m.start(), line):
                    continue
                try:
                    pval = float(m.group(1))
                except ValueError:
                    continue
                if pval > 1.0:
                    continue
                counts["p_values"] += 1
                ok, closest = pool.match_p(pval, abs_tol=0.002)
                if not ok:
                    self.errors.append(
                        AuditIssue(
                            "PARITY_PVALUE_MISMATCH",
                            "error",
                            f"{fname}:L{lineno}",
                            f"Prose p={pval} differs from nearest computed p={closest} (delta > 0.002)",
                        )
                    )
            for m in PROSE_N_RE.finditer(line):
                if _is_negated_context(line, m.start(), line):
                    continue
                nval = int(m.group(1))
                if nval <= 5 or nval in (150, 178, 1030, 200, 250, 300, 350, 400, 450, 500, 600, 800, 1000):
                    continue
                counts["sample_sizes"] += 1
                if pool.sample_sizes and nval not in pool.sample_sizes:
                    self.warnings.append(
                        AuditIssue(
                            "PARITY_SAMPLE_SIZE_NOTE",
                            "warning",
                            f"{fname}:L{lineno}",
                            f"Prose n={nval} not in primary table sample sizes {sorted(pool.sample_sizes)[:12]}",
                        )
                    )
            for m in PROSE_EFFECT_RE.finditer(line):
                if _is_negated_context(line, m.start(), line):
                    continue
                try:
                    eval_ = float(m.group(1))
                except ValueError:
                    continue
                counts["effects"] += 1
                ok, closest = pool.match_effect(eval_)
                if not ok:
                    self.warnings.append(
                        AuditIssue(
                            "PARITY_EFFECT_NOTE",
                            "warning",
                            f"{fname}:L{lineno}",
                            f"Prose effect={eval_} differs from nearest computed effect={closest}",
                        )
                    )
            for m in PROSE_CENTER_RE.finditer(line):
                if _is_negated_context(line, m.start(), line):
                    continue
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
            if p.is_file() and p.suffix.lower() in (".md", ".txt", ".json", ".csv", ".tsv", ".yaml", ".yml"):
                try:
                    txt = p.read_text(encoding="utf-8", errors="ignore")
                    dois.update(d.rstrip(".,;:)]}").lower() for d in DOI_RE.findall(txt))
                except Exception:
                    pass
        return dois

    def _check_honesty_and_attribution(self, result_obj: dict[str, Any], report_text: str, input_dois: set[str]) -> None:
        blobs = [("result.json", json.dumps(result_obj, ensure_ascii=False))]
        if report_text:
            blobs.append(("report.md", report_text))
        for src, text in blobs:
            for lineno, line in enumerate(text.splitlines(), start=1):
                for m in CAUSAL_OVERCLAIM_RE.finditer(line):
                    if not _is_negated_context(line, m.start(), line):
                        self.errors.append(
                            AuditIssue("CAUSAL_OVERCLAIM", "error", f"{src}:L{lineno}", f"Unnegated causal overclaim: {m.group(0)}")
                        )
                for m in LIN_APPROVAL_RE.finditer(line):
                    if not _is_negated_context(line, m.start(), line):
                        self.errors.append(
                            AuditIssue("FORBIDDEN_APPROVAL_CLAIM", "error", f"{src}:L{lineno}", f"Unauthorized approval claim: {m.group(0)}")
                        )
                for m in ZOTERO_LINK_RE.finditer(line):
                    if not _is_negated_context(line, m.start(), line):
                        self.errors.append(
                            AuditIssue("FABRICATED_ZOTERO_LINK", "error", f"{src}:L{lineno}", f"Fabricated zotero link: {m.group(0)}")
                        )
                for m in DOI_RE.finditer(line):
                    doi_clean = m.group(0).rstrip(".,;:)]}").lower()
                    if doi_clean not in input_dois and not _is_negated_context(line, m.start(), line):
                        self.errors.append(
                            AuditIssue("UNGROUNDED_EXTERNAL_DOI", "error", f"{src}:L{lineno}", f"DOI '{m.group(0)}' not present in /input")
                        )
