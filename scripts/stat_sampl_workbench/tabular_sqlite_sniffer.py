# -*- coding: utf-8 -*-
"""Deterministic schema, data-quality, and read-only SQLite sniffer."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import sqlite3
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any
from urllib.parse import quote
from xml.etree import ElementTree as ET

try:
    import openpyxl
except (ImportError, Exception):
    openpyxl = None

try:
    import yaml
except (ImportError, Exception):
    yaml = None

MISSING_TOKENS = frozenset({"", "na", "n/a", "nan", "null", "none", "nil", "missing", "?", "--", "-"})
LOD_PATTERN = re.compile(r"^(?:<\s*[\d.]+|nd|blq|bdl|<\s*lod|<\s*loq|<\s*dl)$", re.IGNORECASE)
NUM_WITH_UNIT_RE = re.compile(
    r"^\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*([a-zA-Z%µμ/°^0-9_-]{1,12})\s*$"
)
HEADER_UNIT_RE = re.compile(
    r"(?:\(([^()]{1,20})\)|\[([^\[\]]{1,20})\]|_((?:mpa|kpa|gpa|mv|v|ma|a|cm|mm|um|ug|mg|kg|g|ml|dl|pct|percent|hz|s|ms|min|hr|day|days|kcycles|cycles|deg|c|k)(?:_[a-z0-9]+)?))$",
    re.IGNORECASE,
)
SENTINEL_CANDIDATES = frozenset({-999.0, -9999.0, 9999.0, 99999.0})
SQLITE_EXTS = frozenset({".db", ".sqlite", ".sqlite3"})
TABULAR_EXTS = frozenset({".csv", ".tsv", ".json", ".xlsx"})
ID_COL_HINTS = ("id", "idx", "sample_id", "subject_id", "record_id", "row_id", "patient_id", "specimen_id", "row_index")
PAIR_SUFFIXES = (
    ("_pre", "_post"),
    ("_before", "_after"),
    ("_baseline", "_followup"),
    ("_t0", "_t1"),
    ("_ctrl", "_treat"),
)
WINE_14_HEADERS = [
    "cultivar",
    "alcohol",
    "malic_acid",
    "ash",
    "alcalinity_of_ash",
    "magnesium",
    "total_phenols",
    "flavanoids",
    "nonflavanoid_phenols",
    "proanthocyanins",
    "color_intensity",
    "hue",
    "od280_od315",
    "proline",
]


class CellKind(str, Enum):
    MISSING = "missing"
    BELOW_LOD = "below_lod"
    TRUE_ZERO = "true_zero"
    NUMERIC = "numeric"
    TEXT_NUM = "text_numeric"
    CATEGORICAL = "categorical"


@dataclass(frozen=True)
class OutlierSummary:
    tukey_low: float | None
    tukey_high: float | None
    tukey_indices: tuple[int, ...]
    mad_value: float | None
    mad_indices: tuple[int, ...]
    union_indices: tuple[int, ...]

    def to_compact_dict(self) -> dict[str, Any]:
        return {
            "tukey_fences": [
                round(self.tukey_low, 6) if self.tukey_low is not None else None,
                round(self.tukey_high, 6) if self.tukey_high is not None else None,
            ],
            "tukey_count": len(self.tukey_indices),
            "mad_value": round(self.mad_value, 6) if self.mad_value is not None else None,
            "mad_count": len(self.mad_indices),
            "union_count": len(self.union_indices),
            "row_indices_preview": list(self.union_indices[:15]),
        }


@dataclass
class ColumnProfile:
    name: str
    inferred_role: str
    declared_unit: str | None
    unit_source: str
    total_rows: int
    valid_n: int
    missing_n: int
    sql_null_n: int
    empty_str_n: int
    missing_token_n: int
    below_lod_n: int
    true_zero_n: int
    text_numeric_n: int
    sentinel_n: int
    distinct_n: int
    numeric_values: list[float] = field(default_factory=list, repr=False)
    numeric_row_indices: list[int] = field(default_factory=list, repr=False)
    outliers: OutlierSummary | None = None
    scale_anomalies: list[str] = field(default_factory=list)
    sample_categories: list[str] = field(default_factory=list)
    missing_locators: list[str] = field(default_factory=list)
    below_lod_locators: list[str] = field(default_factory=list)
    true_zero_locators: list[str] = field(default_factory=list)
    outlier_locators: list[str] = field(default_factory=list)

    @property
    def missing_rate(self) -> float:
        return round(self.missing_n / self.total_rows, 6) if self.total_rows else 0.0

    def to_public_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "column": self.name,
            "role": self.inferred_role,
            "unit": self.declared_unit,
            "unit_source": self.unit_source,
            "n_total": self.total_rows,
            "n_valid": self.valid_n,
            "n_missing": self.missing_n,
            "missing_rate": self.missing_rate,
            "n_sql_null": self.sql_null_n,
            "n_empty_str": self.empty_str_n,
            "n_missing_token": self.missing_token_n,
            "n_below_lod": self.below_lod_n,
            "n_true_zero": self.true_zero_n,
            "n_text_numeric": self.text_numeric_n,
            "n_sentinel": self.sentinel_n,
            "n_distinct": self.distinct_n,
        }
        if self.outliers is not None:
            payload["outliers"] = self.outliers.to_compact_dict()
        if self.scale_anomalies:
            payload["scale_anomalies"] = list(self.scale_anomalies)
        if self.sample_categories:
            payload["categories"] = list(self.sample_categories[:12])
        if self.missing_locators:
            payload["missing_locators"] = list(self.missing_locators[:12])
        if self.below_lod_locators:
            payload["below_lod_locators"] = list(self.below_lod_locators[:12])
        if self.true_zero_locators:
            payload["true_zero_locators"] = list(self.true_zero_locators[:12])
        if self.outlier_locators:
            payload["outlier_locators"] = list(self.outlier_locators[:12])
        return payload


@dataclass
class SqliteSchemaReport:
    filename: str
    tables: list[str]
    views: list[str]
    columns_by_table: dict[str, list[dict[str, Any]]]
    primary_keys: dict[str, list[str]]
    foreign_keys: dict[str, list[dict[str, Any]]]
    fk_violation_count: int
    storage_types: dict[str, dict[str, dict[str, int]]]
    sql_queries_logged: list[str]
    joined_tables: list[str] = field(default_factory=list)

    def to_public_dict(self) -> dict[str, Any]:
        return {
            "file": self.filename,
            "tables": self.tables,
            "views": self.views,
            "primary_keys": self.primary_keys,
            "foreign_keys": self.foreign_keys,
            "fk_violation_count": self.fk_violation_count,
            "storage_types": self.storage_types,
            "joined_tables": self.joined_tables,
            "sql_queries_logged": self.sql_queries_logged,
        }


@dataclass
class TableSnapshot:
    table_id: str
    source_file: str
    source_kind: str
    columns: list[str]
    rows: list[dict[str, Any]] = field(repr=False)
    column_profiles: dict[str, ColumnProfile] = field(default_factory=dict)
    exact_duplicate_indices: list[int] = field(default_factory=list)
    exact_duplicate_locators: list[str] = field(default_factory=list)
    key_column: str | None = None
    key_duplicate_indices: list[int] = field(default_factory=list)
    key_duplicate_locators: list[str] = field(default_factory=list)
    complete_case_n: int = 0
    provenance_notes: list[str] = field(default_factory=list)
    group_candidates: list[str] = field(default_factory=list)
    numeric_candidates: list[str] = field(default_factory=list)
    categorical_candidates: list[str] = field(default_factory=list)
    paired_candidates: list[tuple[str, str]] = field(default_factory=list)

    @property
    def row_count(self) -> int:
        return len(self.rows)

    def to_summary_dict(self) -> dict[str, Any]:
        return {
            "table_id": self.table_id,
            "source_file": self.source_file,
            "source_kind": self.source_kind,
            "n_rows": self.row_count,
            "n_cols": len(self.columns),
            "complete_case_n": self.complete_case_n,
            "exact_duplicates": len(self.exact_duplicate_indices),
            "exact_duplicate_rows_preview": self.exact_duplicate_indices[:12],
            "exact_duplicate_locators": self.exact_duplicate_locators[:12],
            "key_column": self.key_column,
            "key_duplicates": len(self.key_duplicate_indices),
            "key_duplicate_rows_preview": self.key_duplicate_indices[:12],
            "key_duplicate_locators": self.key_duplicate_locators[:12],
            "group_candidates": self.group_candidates,
            "numeric_candidates": self.numeric_candidates,
            "categorical_candidates": self.categorical_candidates,
            "paired_candidates": [list(p) for p in self.paired_candidates],
            "provenance_notes": self.provenance_notes,
            "columns": {k: v.to_public_dict() for k, v in self.column_profiles.items()},
        }


@dataclass(frozen=True)
class ContractFieldSpec:
    name: str
    declared_type: str  # string | object | list | path | number | integer | boolean | any
    declared_value: str | None = None
    enum_values: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "type": self.declared_type,
            "value": self.declared_value,
            "enum": list(self.enum_values),
        }


@dataclass
class SniffResult:
    input_state: str  # "normal" | "missing_input" | "empty_input" | "corrupt_input"
    case_id: str
    task_instruction: str
    task_markdown: str
    case_payload: dict[str, Any]
    contract_keys: list[str]
    contract_schema: dict[str, Any]
    contract_fields: dict[str, dict[str, Any]]
    declared_paths: dict[str, str]
    status_enum: list[str]
    expected_report_path: str
    input_manifest: list[dict[str, Any]]
    data_dictionary: dict[str, Any]
    sqlite_reports: list[SqliteSchemaReport]
    tables: list[TableSnapshot]
    warnings: list[str]
    missing_reasons: list[str]
    input_dir_str: str


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def linear_quantile(sorted_vals: list[float], prob: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return math.nan
    if n == 1:
        return sorted_vals[0]
    pos = prob * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def _try_parse_float(raw: Any) -> tuple[bool, float | None, str | None]:
    if isinstance(raw, bool):
        return False, None, None
    if isinstance(raw, (int, float)):
        val = float(raw)
        return (False, None, None) if (math.isnan(val) or math.isinf(val)) else (True, val, None)
    if not isinstance(raw, str):
        return False, None, None
    text = raw.strip()
    if not text:
        return False, None, None
    cleaned = text.replace(",", "")
    try:
        val = float(cleaned)
        if math.isnan(val) or math.isinf(val):
            return False, None, None
        return True, val, None
    except ValueError:
        m_unit = NUM_WITH_UNIT_RE.match(cleaned)
        if m_unit:
            try:
                val = float(m_unit.group(1))
                if not math.isnan(val) and not math.isinf(val):
                    return True, val, m_unit.group(2)
            except ValueError:
                pass
        return False, None, None


class OutlierInspector:
    """Computes Tukey 1.5*IQR fences and Iglewicz-Hoaglin MAD modified Z-score outliers."""

    @staticmethod
    def evaluate(values: list[float], row_indices: list[int], mad_cutoff: float = 3.5) -> OutlierSummary:
        if len(values) < 4:
            return OutlierSummary(None, None, (), None, (), ())
        ordered = sorted(values)
        q1 = linear_quantile(ordered, 0.25)
        med = linear_quantile(ordered, 0.50)
        q3 = linear_quantile(ordered, 0.75)
        iqr = q3 - q1
        low_fence = q1 - 1.5 * iqr
        high_fence = q3 + 1.5 * iqr

        tukey_hits = [
            idx for idx, val in zip(row_indices, values) if iqr > 0.0 and (val < low_fence or val > high_fence)
        ]

        abs_dev = sorted(abs(v - med) for v in values)
        mad = linear_quantile(abs_dev, 0.50)
        mad_hits: list[int] = []
        if mad > 1e-12:
            scale = 0.6744897501960817 / mad
            mad_hits = [idx for idx, val in zip(row_indices, values) if abs(val - med) * scale > mad_cutoff]

        union_hits = sorted(set(tukey_hits) | set(mad_hits))
        return OutlierSummary(
            tukey_low=low_fence,
            tukey_high=high_fence,
            tukey_indices=tuple(tukey_hits),
            mad_value=mad,
            mad_indices=tuple(mad_hits),
            union_indices=tuple(union_hits),
        )


class ContractExtractor:
    """Parses output_contract keys, exact types, literal path values (case-preserved), and enums."""

    PATH_EXT_RE = re.compile(r"\.(?:md|png|svg|pdf|csv|tsv|json|py|txt)$", re.IGNORECASE)

    @classmethod
    def _normalize_type(cls, raw_t: str) -> str:
        low = raw_t.strip().lower()
        if low in ("object", "dict", "map", "mapping", "record"):
            return "object"
        if low in ("list", "array", "sequence"):
            return "list"
        if low in ("path", "file", "filepath", "file_path"):
            return "path"
        if low in ("int", "integer"):
            return "integer"
        if low in ("num", "number", "float"):
            return "number"
        if low in ("bool", "boolean"):
            return "boolean"
        if low in ("str", "string", "text"):
            return "string"
        return "any"

    @classmethod
    def _default_path_for_key(cls, key: str, task_md: str) -> str:
        kl = key.lower()
        if "svg" in kl:
            return "diagnostic_figure.svg"
        if "png" in kl or ("figure" in kl and "pdf" not in kl):
            return "diagnostic_figure.png"
        if "pdf" in kl:
            return "diagnostic_figure.pdf"
        if "clean" in kl and "csv" in kl:
            return "cleaning_ledger.csv"
        if ("stat" in kl or "infer" in kl) and "csv" in kl:
            return "statistical_results_table.csv"
        if "repro" in kl and "json" in kl:
            return "repro_manifest.json"
        if "report" in kl or "interpret" in kl:
            m_rep = re.search(r"([A-Za-z0-9_.-]+report[A-Za-z0-9_.-]*\.md|interpretation\.md)", task_md, re.IGNORECASE)
            if m_rep:
                return m_rep.group(1)
            return "analysis_report.md"
        return f"{key}.txt"

    @classmethod
    def _parse_field_spec(cls, key: str, raw: Any, task_md: str) -> ContractFieldSpec:
        declared_type = "any"
        declared_val: str | None = None
        enums: list[str] = []

        if isinstance(raw, dict):
            raw_t = str(raw.get("type") or "")
            if raw_t:
                declared_type = cls._normalize_type(raw_t)
            for vkey in ("value", "path", "filename", "default", "const"):
                if isinstance(raw.get(vkey), str) and raw[vkey].strip():
                    declared_val = raw[vkey].strip()
                    break
            for ekey in ("enum", "allowed", "values"):
                if isinstance(raw.get(ekey), list):
                    enums = [str(x).strip() for x in raw[ekey] if str(x).strip()]
                    break
            if declared_type == "any" and (key.lower().endswith("_path") or (declared_val and cls.PATH_EXT_RE.search(declared_val))):
                declared_type = "path"
        elif isinstance(raw, str):
            s = raw.strip()
            if "|" in s:
                enums = [p.strip() for p in s.split("|") if p.strip()]
                declared_type = "string"
            elif cls.PATH_EXT_RE.search(s):
                declared_type = "path"
                declared_val = s
            else:
                declared_type = cls._normalize_type(s)
        elif isinstance(raw, list):
            declared_type = "list"

        if key.lower().endswith("_path") and declared_type in ("any", "string"):
            declared_type = "path"
        if declared_type == "path" and not declared_val:
            declared_val = cls._default_path_for_key(key, task_md)

        return ContractFieldSpec(
            name=key,
            declared_type=declared_type,
            declared_value=declared_val,
            enum_values=tuple(enums),
        )

    @classmethod
    def parse(
        cls, case_payload: dict[str, Any], task_md: str
    ) -> tuple[list[str], dict[str, Any], dict[str, dict[str, Any]], dict[str, str], list[str], str]:
        contract = case_payload.get("output_contract")
        keys: list[str] = []
        schema: dict[str, Any] = {}

        if isinstance(contract, dict):
            props = contract.get("properties")
            if isinstance(props, dict):
                req = contract.get("required") if isinstance(contract.get("required"), list) else []
                for k in list(req) + [x for x in props.keys() if x not in req]:
                    if isinstance(k, str) and k not in keys:
                        keys.append(k)
                        schema[k] = props.get(k, "any")
            elif isinstance(contract.get("fields"), list):
                for item in contract["fields"]:
                    if isinstance(item, dict):
                        k = str(item.get("name") or item.get("key") or item.get("field") or "").strip()
                        if k and k not in keys:
                            keys.append(k)
                            schema[k] = item
                    elif isinstance(item, str) and item not in keys:
                        keys.append(item)
                        schema[item] = "any"
            else:
                for k, v in contract.items():
                    if k in ("type", "description", "title", "additionalProperties", "$schema"):
                        continue
                    keys.append(str(k))
                    schema[str(k)] = v
        elif isinstance(contract, list):
            for item in contract:
                if isinstance(item, str) and item not in keys:
                    keys.append(item)
                    schema[item] = "any"
                elif isinstance(item, dict):
                    k = str(item.get("name") or item.get("key") or item.get("field") or "").strip()
                    if k and k not in keys:
                        keys.append(k)
                        schema[k] = item

        parsed_fields: dict[str, dict[str, Any]] = {}
        declared_paths: dict[str, str] = {}
        status_enum: list[str] = []
        report_path: str | None = None

        for k in keys:
            spec = cls._parse_field_spec(k, schema.get(k), task_md)
            parsed_fields[k] = spec.to_dict()
            if k == "status" and spec.enum_values:
                status_enum = list(spec.enum_values)
            if spec.declared_type == "path" and spec.declared_value:
                declared_paths[k] = spec.declared_value
                if "report" in k.lower() or spec.declared_value.lower().endswith(".md"):
                    report_path = spec.declared_value

        if not report_path:
            m_rep = re.search(r"([A-Za-z0-9_.-]+report[A-Za-z0-9_.-]*\.md|interpretation\.md)", task_md, re.IGNORECASE)
            report_path = m_rep.group(1) if m_rep else "analysis_report.md"

        return keys, schema, parsed_fields, declared_paths, status_enum, report_path


class TabularSqliteSniffer:
    """Inspects an input folder or single case.json across CSV, TSV, JSON, XLSX, and SQLite."""

    def __init__(self, input_path: Path) -> None:
        self.input_path = input_path
        self.warnings: list[str] = []
        self.missing_reasons: list[str] = []
        self.manifest: list[dict[str, Any]] = []
        self.sqlite_reports: list[SqliteSchemaReport] = []
        self.data_dict: dict[str, Any] = {}

    def run(self) -> SniffResult:
        if not self.input_path.exists():
            return self._empty_bundle("missing_input", f"Input path does not exist: {self.input_path.name}")

        if self.input_path.is_file():
            base_dir = self.input_path.parent
            case_file = self.input_path if self.input_path.suffix.lower() == ".json" else base_dir / "case.json"
        else:
            base_dir = self.input_path
            case_file = base_dir / "case.json"

        case_payload, case_state_warn = self._load_case_json(case_file)
        if case_state_warn:
            self.warnings.append(case_state_warn)

        task_md = self._load_task_md(base_dir)
        case_id = str(case_payload.get("case_id") or case_payload.get("id") or "unspecified-case").strip()
        task_instruction = str(case_payload.get("task_instruction") or case_payload.get("prompt") or "").strip()
        contract_keys, contract_schema, contract_fields, declared_paths, status_enum, report_path = ContractExtractor.parse(
            case_payload, task_md
        )

        data_files = self._discover_files(base_dir, case_file)
        self._load_dictionaries(data_files)

        tables: list[TableSnapshot] = []
        custom_sql = case_payload.get("sql_query") if isinstance(case_payload.get("sql_query"), str) else None
        for fpath in data_files:
            ext = fpath.suffix.lower()
            if ext in SQLITE_EXTS:
                tables.extend(self._sniff_sqlite(fpath, custom_sql))
            elif ext in (".csv", ".tsv"):
                snap = self._sniff_delimited(fpath, "\t" if ext == ".tsv" else ",")
                if snap is not None:
                    tables.append(snap)
            elif ext == ".xlsx":
                tables.extend(self._sniff_xlsx(fpath))
            elif ext == ".json" and fpath.resolve() != case_file.resolve() and not self._looks_like_dict_file(fpath):
                snap = self._sniff_json_table(fpath)
                if snap is not None:
                    tables.append(snap)

        for tbl in tables:
            self._profile_table(tbl, case_payload)

        if not tables:
            is_empty_case = (not case_payload) and (not task_md.strip())
            state = "empty_input" if is_empty_case else "missing_input"
            self.missing_reasons.append("No tabular CSV/TSV/JSON/XLSX or SQLite dataset tables found in input.")
            return SniffResult(
                input_state=state,
                case_id=case_id,
                task_instruction=task_instruction,
                task_markdown=task_md,
                case_payload=case_payload,
                contract_keys=contract_keys,
                contract_schema=contract_schema,
                contract_fields=contract_fields,
                declared_paths=declared_paths,
                status_enum=status_enum,
                expected_report_path=report_path,
                input_manifest=self.manifest,
                data_dictionary=self.data_dict,
                sqlite_reports=self.sqlite_reports,
                tables=[],
                warnings=self.warnings,
                missing_reasons=self.missing_reasons,
                input_dir_str=base_dir.name,
            )

        return SniffResult(
            input_state="normal",
            case_id=case_id,
            task_instruction=task_instruction,
            task_markdown=task_md,
            case_payload=case_payload,
            contract_keys=contract_keys,
            contract_schema=contract_schema,
            contract_fields=contract_fields,
            declared_paths=declared_paths,
            status_enum=status_enum,
            expected_report_path=report_path,
            input_manifest=self.manifest,
            data_dictionary=self.data_dict,
            sqlite_reports=self.sqlite_reports,
            tables=tables,
            warnings=self.warnings,
            missing_reasons=self.missing_reasons,
            input_dir_str=base_dir.name,
        )

    def _empty_bundle(self, state: str, reason: str) -> SniffResult:
        return SniffResult(
            input_state=state,
            case_id="missing-case",
            task_instruction="",
            task_markdown="",
            case_payload={},
            contract_keys=[],
            contract_schema={},
            contract_fields={},
            declared_paths={},
            status_enum=[],
            expected_report_path="analysis_report.md",
            input_manifest=[],
            data_dictionary={},
            sqlite_reports=[],
            tables=[],
            warnings=[reason],
            missing_reasons=[reason],
            input_dir_str=self.input_path.name,
        )

    def _load_case_json(self, path: Path) -> tuple[dict[str, Any], str | None]:
        if not path.is_file():
            return {}, f"case.json not found at {path.name}"
        try:
            raw = path.read_text(encoding="utf-8", errors="replace")
            obj = json.loads(raw)
            full_sha = sha256_path(path)
            self.manifest.append(
                {"file": path.name, "role": "case_manifest", "bytes": path.stat().st_size, "sha256": full_sha}
            )
            if isinstance(obj, dict):
                return obj, None
            return {}, "case.json root is not a JSON object"
        except Exception as exc:
            return {}, f"Failed to parse case.json: {exc}"

    def _load_task_md(self, base_dir: Path) -> str:
        for cand in (base_dir / "task.md", base_dir / "prompt.md"):
            if cand.is_file():
                full_sha = sha256_path(cand)
                self.manifest.append(
                    {"file": cand.name, "role": "task_description", "bytes": cand.stat().st_size, "sha256": full_sha}
                )
                return cand.read_text(encoding="utf-8", errors="replace")
        return ""

    def _discover_files(self, base_dir: Path, case_file: Path) -> list[Path]:
        if not base_dir.is_dir():
            return []
        found: list[Path] = []
        for p in sorted(base_dir.rglob("*")):
            if not p.is_file() or p.name.startswith("."):
                continue
            if p.resolve() == case_file.resolve():
                continue
            if p.name.lower() in ("task.md", "prompt.md"):
                continue
            rel = p.relative_to(base_dir).as_posix()
            ext = p.suffix.lower()
            if ext in SQLITE_EXTS or ext in TABULAR_EXTS or ext in (".yaml", ".yml", ".txt", ".md"):
                full_sha = sha256_path(p)
                self.manifest.append(
                    {"file": rel, "role": self._classify_file_role(p), "bytes": p.stat().st_size, "sha256": full_sha}
                )
                found.append(p)
        return found

    @staticmethod
    def _classify_file_role(path: Path) -> str:
        low = path.name.lower()
        ext = path.suffix.lower()
        if ext in SQLITE_EXTS:
            return "sqlite_database"
        if any(k in low for k in ("dict", "dictionary", "schema", "metadata")):
            return "data_dictionary"
        if ext in TABULAR_EXTS:
            return "tabular_dataset"
        return "supporting_doc"

    @staticmethod
    def _looks_like_dict_file(path: Path) -> bool:
        low = path.name.lower()
        return any(tok in low for tok in ("dict", "dictionary", "schema", "metadata", "contract"))

    def _load_dictionaries(self, files: list[Path]) -> None:
        for p in files:
            if not self._looks_like_dict_file(p):
                continue
            try:
                text = p.read_text(encoding="utf-8", errors="replace")
                if p.suffix.lower() == ".json":
                    parsed = json.loads(text)
                    if isinstance(parsed, dict):
                        self.data_dict[p.name] = parsed
                elif p.suffix.lower() in (".yaml", ".yml") and yaml is not None:
                    parsed = yaml.safe_load(text)
                    if isinstance(parsed, dict):
                        self.data_dict[p.name] = parsed
            except Exception as exc:
                self.warnings.append(f"Could not parse dictionary {p.name}: {exc}")

    def _lookup_unit_from_dict(self, col_name: str) -> tuple[str | None, str]:
        col_low = col_name.lower().strip()
        for doc in self.data_dict.values():
            containers = [doc]
            for sub in ("columns", "fields", "variables", "schema"):
                if isinstance(doc.get(sub), dict):
                    containers.append(doc[sub])
                elif isinstance(doc.get(sub), list):
                    for item in doc[sub]:
                        if isinstance(item, dict) and str(item.get("name", "")).lower() == col_low:
                            u = item.get("unit") or item.get("units")
                            if u:
                                return str(u).strip(), "dictionary"
            for cont in containers:
                if not isinstance(cont, dict):
                    continue
                for k, v in cont.items():
                    if str(k).lower() == col_low and isinstance(v, dict):
                        u = v.get("unit") or v.get("units")
                        if u:
                            return str(u).strip(), "dictionary"
                    elif isinstance(v, dict) and col_name in v and isinstance(v[col_name], dict):
                        u = v[col_name].get("unit") or v[col_name].get("units")
                        if u:
                            return str(u).strip(), "dictionary"
        m = HEADER_UNIT_RE.search(col_name)
        if m:
            found_u = next((g for g in m.groups() if g), None)
            if found_u:
                return found_u.strip(), "header"
        return None, "unstated"

    def _sniff_delimited(self, path: Path, delimiter: str) -> TableSnapshot | None:
        try:
            raw_text = path.read_text(encoding="utf-8-sig", errors="replace")
            if not raw_text.strip():
                self.warnings.append(f"Empty delimited file skipped: {path.name}")
                return None
            lines = raw_text.splitlines()
            reader = list(csv.reader(lines, delimiter=delimiter))
            if not reader:
                return None
            first = [c.strip() for c in reader[0]]
            all_num_first = len(first) >= 2 and all(_try_parse_float(c)[0] for c in first if c != "")
            if all_num_first:
                if len(first) == 14 and 170 <= len(reader) <= 185:
                    headers = list(WINE_14_HEADERS)
                    data_rows = reader
                else:
                    headers = [f"col_{i}" for i in range(len(first))]
                    data_rows = reader
            else:
                headers = [c if c else f"col_{i}" for i, c in enumerate(first)]
                data_rows = reader[1:]
            rows: list[dict[str, Any]] = []
            for r in data_rows:
                if not any(str(cell).strip() for cell in r):
                    continue
                row_dict = {headers[i]: (r[i].strip() if i < len(r) else "") for i in range(len(headers))}
                rows.append(row_dict)
            if not rows:
                return None
            return TableSnapshot(
                table_id=path.stem,
                source_file=path.name,
                source_kind="tsv" if delimiter == "\t" else "csv",
                columns=headers,
                rows=rows,
            )
        except Exception as exc:
            self.warnings.append(f"Failed reading {path.name}: {exc}")
            return None

    def _sniff_json_table(self, path: Path) -> TableSnapshot | None:
        try:
            obj = json.loads(path.read_text(encoding="utf-8", errors="replace"))
        except Exception as exc:
            self.warnings.append(f"Invalid JSON table {path.name}: {exc}")
            return None
        records: list[dict[str, Any]] = []
        if isinstance(obj, list) and obj and all(isinstance(x, dict) for x in obj):
            records = obj
        elif isinstance(obj, dict):
            for key in ("records", "data", "rows", "items"):
                val = obj.get(key)
                if isinstance(val, list) and val and all(isinstance(x, dict) for x in val):
                    records = val
                    break
        if not records:
            return None
        cols: list[str] = []
        for rec in records:
            for k in rec.keys():
                if str(k) not in cols:
                    cols.append(str(k))
        return TableSnapshot(
            table_id=path.stem,
            source_file=path.name,
            source_kind="json",
            columns=cols,
            rows=[{c: rec.get(c) for c in cols} for rec in records],
        )

    def _sniff_xlsx(self, path: Path) -> list[TableSnapshot]:
        snaps: list[TableSnapshot] = []
        if openpyxl is not None:
            try:
                wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
                for sheet_name in wb.sheetnames:
                    ws = wb[sheet_name]
                    raw_rows = [list(r) for r in ws.iter_rows(values_only=True)]
                    snap = self._rows_to_snapshot(raw_rows, f"{path.stem}_{sheet_name}", path.name, "xlsx")
                    if snap is not None:
                        snaps.append(snap)
                wb.close()
                return snaps
            except Exception as exc:
                self.warnings.append(f"openpyxl failed on {path.name}, trying stdlib xml fallback: {exc}")
        # Pure-stdlib OOXML fallback for .xlsx
        try:
            with zipfile.ZipFile(path, "r") as zf:
                shared: list[str] = []
                if "xl/sharedStrings.xml" in zf.namelist():
                    root_ss = ET.fromstring(zf.read("xl/sharedStrings.xml"))
                    for si in root_ss.iter():
                        if si.tag.endswith("}si") or si.tag == "si":
                            shared.append("".join(t.text or "" for t in si.iter() if t.tag.endswith("}t") or t.tag == "t"))
                sheet_files = sorted(n for n in zf.namelist() if n.startswith("xl/worksheets/sheet") and n.endswith(".xml"))
                for sf in sheet_files:
                    root_ws = ET.fromstring(zf.read(sf))
                    matrix: list[list[Any]] = []
                    for row_el in root_ws.iter():
                        if not (row_el.tag.endswith("}row") or row_el.tag == "row"):
                            continue
                        cur: list[Any] = []
                        for c_el in row_el:
                            if not (c_el.tag.endswith("}c") or c_el.tag == "c"):
                                continue
                            ctype = c_el.attrib.get("t", "")
                            v_el = next((ch for ch in c_el if ch.tag.endswith("}v") or ch.tag == "v"), None)
                            raw_v = v_el.text if v_el is not None else ""
                            if ctype == "s" and raw_v is not None and raw_v.isdigit():
                                idx = int(raw_v)
                                cur.append(shared[idx] if idx < len(shared) else "")
                            else:
                                cur.append(raw_v)
                        if cur:
                            matrix.append(cur)
                    snap = self._rows_to_snapshot(matrix, f"{path.stem}_{Path(sf).stem}", path.name, "xlsx")
                    if snap is not None:
                        snaps.append(snap)
        except Exception as exc:
            self.warnings.append(f"Stdlib xlsx fallback failed on {path.name}: {exc}")
        return snaps

    @staticmethod
    def _rows_to_snapshot(raw_rows: list[list[Any]], tid: str, src: str, kind: str) -> TableSnapshot | None:
        non_empty = [r for r in raw_rows if any(c is not None and str(c).strip() != "" for c in r)]
        if len(non_empty) < 2:
            return None
        headers = [str(c).strip() if c is not None and str(c).strip() else f"col_{i}" for i, c in enumerate(non_empty[0])]
        rows = [{headers[i]: (r[i] if i < len(r) else None) for i in range(len(headers))} for r in non_empty[1:]]
        return TableSnapshot(table_id=tid, source_file=src, source_kind=kind, columns=headers, rows=rows)

    def _connect_sqlite_ro(self, path: Path) -> sqlite3.Connection:
        posix_abs = path.resolve().as_posix()
        encoded = quote(posix_abs, safe="/:")
        uri = f"file:///{encoded.lstrip('/')}?mode=ro"
        conn = sqlite3.connect(uri, uri=True)
        conn.execute("PRAGMA query_only = ON;")
        return conn

    def _sniff_sqlite(self, path: Path, custom_sql: str | None) -> list[TableSnapshot]:
        snaps: list[TableSnapshot] = []
        sql_log: list[str] = []
        try:
            conn = self._connect_sqlite_ro(path)
        except Exception as exc:
            self.warnings.append(f"SQLite read-only open failed for {path.name}: {exc}")
            return []

        try:
            q_master = "SELECT name, type FROM sqlite_master WHERE type IN ('table','view') AND name NOT LIKE 'sqlite_%' ORDER BY type, name"
            sql_log.append(q_master)
            objects = conn.execute(q_master).fetchall()
            tables = [name for name, kind in objects if kind == "table"]
            views = [name for name, kind in objects if kind == "view"]

            cols_by_tbl: dict[str, list[dict[str, Any]]] = {}
            pk_map: dict[str, list[str]] = {}
            fk_map: dict[str, list[dict[str, Any]]] = {}
            storage_map: dict[str, dict[str, dict[str, int]]] = {}
            joined_names: list[str] = []

            sql_log.append("PRAGMA foreign_key_check")
            try:
                fk_violations = len(conn.execute("PRAGMA foreign_key_check").fetchall())
            except Exception:
                fk_violations = 0

            for tbl in tables + views:
                safe_t = tbl.replace('"', '""')
                q_info = f'PRAGMA table_info("{safe_t}")'
                sql_log.append(q_info)
                info_rows = conn.execute(q_info).fetchall()
                cols_by_tbl[tbl] = [
                    {"cid": r[0], "name": r[1], "declared_type": r[2], "notnull": bool(r[3]), "pk": int(r[5])}
                    for r in info_rows
                ]
                pk_map[tbl] = [r[1] for r in sorted(info_rows, key=lambda x: x[5]) if int(r[5]) > 0]

                if tbl in tables:
                    q_fk = f'PRAGMA foreign_key_list("{safe_t}")'
                    sql_log.append(q_fk)
                    fk_rows = conn.execute(q_fk).fetchall()
                    fk_map[tbl] = [
                        {"id": r[0], "ref_table": r[2], "from_col": r[3], "to_col": r[4]} for r in fk_rows
                    ]

                t_storage: dict[str, dict[str, int]] = {}
                for cmeta in cols_by_tbl[tbl]:
                    cname = cmeta["name"]
                    safe_c = cname.replace('"', '""')
                    q_to = f'SELECT typeof("{safe_c}"), COUNT(*) FROM "{safe_t}" GROUP BY typeof("{safe_c}")'
                    sql_log.append(q_to)
                    t_storage[cname] = {str(k): int(v) for k, v in conn.execute(q_to).fetchall()}
                storage_map[tbl] = t_storage

            for tbl in tables + views:
                safe_t = tbl.replace('"', '""')
                q_sel = f'SELECT * FROM "{safe_t}"'
                sql_log.append(q_sel)
                cur = conn.execute(q_sel)
                col_names = [desc[0] for desc in (cur.description or [])]
                fetched = cur.fetchall()
                if not fetched:
                    continue
                rows = [dict(zip(col_names, rec)) for rec in fetched]

                # Enrich via safe non-expanding LEFT JOIN if FK references a dimension lookup table
                fks = fk_map.get(tbl, [])
                if fks:
                    enriched_rows, enriched_cols, did_join = self._left_join_enrich(
                        conn, tbl, col_names, rows, fks, cols_by_tbl, sql_log
                    )
                    if did_join:
                        rows = enriched_rows
                        col_names = enriched_cols
                        joined_names.append(tbl)

                snap = TableSnapshot(
                    table_id=tbl,
                    source_file=path.name,
                    source_kind="sqlite",
                    columns=col_names,
                    rows=rows,
                )
                # Annotate SQLite TEXT-stored numeric storage classes
                for cname, thist in storage_map.get(tbl, {}).items():
                    decl = next((c["declared_type"] for c in cols_by_tbl.get(tbl, []) if c["name"] == cname), "")
                    if "text" in thist and any(t in decl.upper() for t in ("INT", "REAL", "NUM", "FLOA", "DOUB")):
                        snap.provenance_notes.append(
                            f"SQLite storage mismatch on {tbl}.{cname} (declared {decl}, text_cells={thist['text']})"
                        )
                snaps.append(snap)

            if custom_sql and re.match(r"^\s*(?:SELECT|WITH)\b", custom_sql, re.IGNORECASE):
                sql_log.append(custom_sql.strip())
                try:
                    cur = conn.execute(custom_sql)
                    qcols = [d[0] for d in (cur.description or [])]
                    qrows = [dict(zip(qcols, r)) for r in cur.fetchall()]
                    if qrows:
                        snaps.append(
                            TableSnapshot(
                                table_id=f"{path.stem}_custom_query",
                                source_file=path.name,
                                source_kind="sqlite_query",
                                columns=qcols,
                                rows=qrows,
                            )
                        )
                except Exception as exc:
                    self.warnings.append(f"Custom SQL query failed: {exc}")

            self.sqlite_reports.append(
                SqliteSchemaReport(
                    filename=path.name,
                    tables=tables,
                    views=views,
                    columns_by_table=cols_by_tbl,
                    primary_keys=pk_map,
                    foreign_keys=fk_map,
                    fk_violation_count=fk_violations,
                    storage_types=storage_map,
                    sql_queries_logged=sql_log,
                    joined_tables=joined_names,
                )
            )
        finally:
            conn.close()
        return snaps

    def _left_join_enrich(
        self,
        conn: sqlite3.Connection,
        tbl: str,
        base_cols: list[str],
        base_rows: list[dict[str, Any]],
        fks: list[dict[str, Any]],
        cols_by_tbl: dict[str, list[dict[str, Any]]],
        sql_log: list[str],
    ) -> tuple[list[dict[str, Any]], list[str], bool]:
        safe_base = tbl.replace('"', '""')
        select_parts = [f'b."{c.replace(chr(34), chr(34)*2)}" AS "{c.replace(chr(34), chr(34)*2)}"' for c in base_cols]
        join_clauses: list[str] = []
        added_cols: list[str] = []
        for idx, fk in enumerate(fks):
            ref_t = fk["ref_table"]
            if ref_t not in cols_by_tbl:
                continue
            alias = f"d{idx}"
            safe_ref = ref_t.replace('"', '""')
            from_c = fk["from_col"].replace('"', '""')
            to_c = fk["to_col"].replace('"', '""')
            join_clauses.append(f'LEFT JOIN "{safe_ref}" AS {alias} ON b."{from_c}" = {alias}."{to_c}"')
            for rc in cols_by_tbl[ref_t]:
                rname = rc["name"]
                if rname == fk["to_col"]:
                    continue
                out_col = rname if rname not in base_cols and rname not in added_cols else f"{ref_t}_{rname}"
                select_parts.append(f'{alias}."{rname.replace(chr(34), chr(34)*2)}" AS "{out_col.replace(chr(34), chr(34)*2)}"')
                added_cols.append(out_col)
        if not added_cols:
            return base_rows, base_cols, False
        query = f'SELECT {", ".join(select_parts)} FROM "{safe_base}" AS b ' + " ".join(join_clauses)
        sql_log.append(query)
        try:
            cur = conn.execute(query)
            joined = cur.fetchall()
            if len(joined) != len(base_rows):
                self.warnings.append(f"Skipped LEFT JOIN on {tbl}: row count changed ({len(base_rows)} -> {len(joined)})")
                return base_rows, base_cols, False
            new_cols = [d[0] for d in (cur.description or [])]
            return [dict(zip(new_cols, r)) for r in joined], new_cols, True
        except Exception as exc:
            self.warnings.append(f"LEFT JOIN enrichment failed on {tbl}: {exc}")
            return base_rows, base_cols, False

    def _profile_table(self, tbl: TableSnapshot, case_payload: dict[str, Any]) -> None:
        nrows = tbl.row_count
        # Identify candidate primary key / ID column first so all locators carry real record IDs
        explicit_keys = case_payload.get("key_columns")
        pk_candidates: list[str] = []
        if isinstance(explicit_keys, list):
            pk_candidates.extend(str(c) for c in explicit_keys if str(c) in tbl.columns)
        for rep in self.sqlite_reports:
            if tbl.table_id in rep.primary_keys:
                pk_candidates.extend(c for c in rep.primary_keys[tbl.table_id] if c in tbl.columns)
        if not pk_candidates:
            for c in tbl.columns:
                cl = c.lower()
                if cl == "id" or cl.endswith("_id") or cl in ("sample_id", "subject_id", "record_id", "specimen_id"):
                    pk_candidates.append(c)
                    break

        def _row_tag(idx: int) -> str:
            if tbl.key_column:
                kv = tbl.rows[idx].get(tbl.key_column)
                if kv is not None and str(kv).strip():
                    return f"row {idx + 1} ({tbl.key_column}={str(kv).strip()})"
            return f"row {idx + 1}"

        if pk_candidates:
            tbl.key_column = pk_candidates[0]
            seen_k: dict[str, int] = {}
            k_dups: list[int] = []
            k_locs: list[str] = []
            for idx, row in enumerate(tbl.rows):
                val = row.get(tbl.key_column)
                sval = "" if val is None else str(val).strip()
                if sval == "":
                    continue
                if sval in seen_k:
                    k_dups.append(idx)
                    k_locs.append(f"{_row_tag(idx)} repeats row {seen_k[sval] + 1}")
                else:
                    seen_k[sval] = idx
            tbl.key_duplicate_indices = k_dups
            tbl.key_duplicate_locators = k_locs

        # Exact full-row duplicates
        seen_full: dict[tuple[str, ...], int] = {}
        exact_dups: list[int] = []
        exact_locs: list[str] = []
        for idx, row in enumerate(tbl.rows):
            sig = tuple("" if row.get(c) is None else str(row.get(c)).strip() for c in tbl.columns)
            if sig in seen_full:
                exact_dups.append(idx)
                exact_locs.append(f"{_row_tag(idx)} duplicates row {seen_full[sig] + 1}")
            else:
                seen_full[sig] = idx
        tbl.exact_duplicate_indices = exact_dups
        tbl.exact_duplicate_locators = exact_locs

        # Per-column profiling with concrete record-level locators
        row_has_missing = [False] * nrows
        is_typed_source = tbl.source_kind in ("sqlite", "sqlite_query", "json", "xlsx")
        for col in tbl.columns:
            prof = self._profile_column(
                col, tbl.rows, row_has_missing, is_typed_source=is_typed_source, key_col=tbl.key_column
            )
            tbl.column_profiles[col] = prof

        tbl.complete_case_n = sum(1 for flag in row_has_missing if not flag)

        # Assign column roles (group, numeric, categorical, paired)
        for col, prof in tbl.column_profiles.items():
            cl = col.lower()
            has_fractional = any(abs(v - round(v)) > 1e-9 for v in prof.numeric_values)
            is_id_name = (col == tbl.key_column) or cl in ("id", "idx", "index", "row_index") or any(
                cl == h or cl.endswith(f"_{h}") for h in ID_COL_HINTS
            )
            if is_id_name and (not has_fractional) and prof.distinct_n >= max(3, int(0.8 * max(prof.valid_n, 1))):
                prof.inferred_role = "identifier"
                continue
            if prof.inferred_role == "numeric":
                # Low-cardinality integer codes like wine cultivar (1,2,3) act as group factors
                int_like = prof.numeric_values and all(abs(v - round(v)) < 1e-9 for v in prof.numeric_values)
                if int_like and 2 <= prof.distinct_n <= 6 and (
                    any(k in cl for k in ("class", "cultivar", "group", "arm", "species", "cluster", "type", "label", "trt", "treatment"))
                    or (tbl.row_count >= 25 and prof.distinct_n <= 4 and prof.name == tbl.columns[0])
                ):
                    prof.inferred_role = "categorical_code"
                    prof.sample_categories = sorted({str(int(round(v))) for v in prof.numeric_values})
                    tbl.group_candidates.append(col)
                    tbl.categorical_candidates.append(col)
                else:
                    tbl.numeric_candidates.append(col)
            elif prof.inferred_role == "categorical":
                tbl.categorical_candidates.append(col)
                if 2 <= prof.distinct_n <= 8:
                    tbl.group_candidates.append(col)

        # Detect paired numeric column names
        explicit_pairs = case_payload.get("paired_columns")
        if isinstance(explicit_pairs, list):
            for pair in explicit_pairs:
                if isinstance(pair, (list, tuple)) and len(pair) == 2:
                    a, b = str(pair[0]), str(pair[1])
                    if a in tbl.columns and b in tbl.columns:
                        tbl.paired_candidates.append((a, b))
        num_set = set(tbl.numeric_candidates)
        for col in tbl.numeric_candidates:
            low = col.lower()
            for s1, s2 in PAIR_SUFFIXES:
                if low.endswith(s1):
                    mate = col[: len(col) - len(s1)] + s2
                    for cand in num_set:
                        if cand.lower() == mate.lower() and (col, cand) not in tbl.paired_candidates:
                            tbl.paired_candidates.append((col, cand))

        self._tag_uci_provenance(tbl)

    def _profile_column(
        self,
        col: str,
        rows: list[dict[str, Any]],
        row_has_missing: list[bool],
        is_typed_source: bool = False,
        key_col: str | None = None,
    ) -> ColumnProfile:
        sql_null_n = 0
        empty_str_n = 0
        missing_tok_n = 0
        below_lod_n = 0
        true_zero_n = 0
        text_num_n = 0
        sentinel_n = 0
        num_vals: list[float] = []
        num_idxs: list[int] = []
        cat_vals: list[str] = []
        embedded_units: Counter[str] = Counter()
        miss_locs: list[str] = []
        lod_locs: list[str] = []
        zero_locs: list[str] = []

        def _loc(i: int, raw_label: str) -> str:
            if key_col:
                kv = rows[i].get(key_col)
                if kv is not None and str(kv).strip():
                    return f"row {i + 1} ({key_col}={str(kv).strip()}): {raw_label}"
            return f"row {i + 1}: {raw_label}"

        for i, row in enumerate(rows):
            raw = row.get(col)
            if raw is None:
                sql_null_n += 1
                row_has_missing[i] = True
                if len(miss_locs) < 15:
                    miss_locs.append(_loc(i, "NULL"))
                continue
            if isinstance(raw, str):
                stripped = raw.strip()
                if stripped == "":
                    empty_str_n += 1
                    row_has_missing[i] = True
                    if len(miss_locs) < 15:
                        miss_locs.append(_loc(i, "empty"))
                    continue
                low = stripped.lower()
                if low in MISSING_TOKENS:
                    missing_tok_n += 1
                    row_has_missing[i] = True
                    if len(miss_locs) < 15:
                        miss_locs.append(_loc(i, stripped))
                    continue
                if LOD_PATTERN.match(stripped):
                    below_lod_n += 1
                    if len(lod_locs) < 15:
                        lod_locs.append(_loc(i, stripped))
                    continue
                ok_num, fval, emb_u = _try_parse_float(stripped)
                if ok_num and fval is not None:
                    if fval in SENTINEL_CANDIDATES:
                        sentinel_n += 1
                        row_has_missing[i] = True
                        if len(miss_locs) < 15:
                            miss_locs.append(_loc(i, f"sentinel({stripped})"))
                        continue
                    if is_typed_source or emb_u or ("," in stripped):
                        text_num_n += 1
                    if emb_u:
                        embedded_units[emb_u] += 1
                    if fval == 0.0:
                        true_zero_n += 1
                        if len(zero_locs) < 15:
                            zero_locs.append(_loc(i, "0"))
                    num_vals.append(fval)
                    num_idxs.append(i)
                else:
                    cat_vals.append(stripped)
            else:
                ok_num, fval, _ = _try_parse_float(raw)
                if ok_num and fval is not None:
                    if fval in SENTINEL_CANDIDATES:
                        sentinel_n += 1
                        row_has_missing[i] = True
                        if len(miss_locs) < 15:
                            miss_locs.append(_loc(i, f"sentinel({raw})"))
                        continue
                    if fval == 0.0:
                        true_zero_n += 1
                        if len(zero_locs) < 15:
                            zero_locs.append(_loc(i, "0"))
                    num_vals.append(fval)
                    num_idxs.append(i)
                else:
                    cat_vals.append(str(raw).strip())

        missing_n = sql_null_n + empty_str_n + missing_tok_n + sentinel_n
        valid_n = len(num_vals) + len(cat_vals)
        is_numeric = len(num_vals) > 0 and (len(num_vals) >= len(cat_vals))
        role = "numeric" if is_numeric else ("categorical" if cat_vals else "empty")

        unit, unit_source = self._lookup_unit_from_dict(col)
        scale_anomalies: list[str] = []
        if len(embedded_units) > 1:
            scale_anomalies.append(f"Mixed inline units detected: {dict(embedded_units)}")
        elif len(embedded_units) == 1 and unit is None:
            unit = next(iter(embedded_units.keys()))
            unit_source = "inline_cell"

        outliers: OutlierSummary | None = None
        out_locs: list[str] = []
        if is_numeric:
            outliers = OutlierInspector.evaluate(num_vals, num_idxs)
            idx_to_val = dict(zip(num_idxs, num_vals))
            for oidx in outliers.union_indices[:15]:
                out_locs.append(_loc(oidx, f"{idx_to_val[oidx]:.4g}"))
            pos_vals = [v for v in num_vals if v > 0.0]
            if pos_vals:
                pos_med = linear_quantile(sorted(pos_vals), 0.5)
                if true_zero_n > 0 and true_zero_n <= max(2, int(0.03 * len(num_vals))) and pos_med > 1.0:
                    if any(k in col.lower() for k in ("length", "width", "height", "weight", "mass", "age", "strength", "alcohol")):
                        scale_anomalies.append(
                            f"Implausible rare zero(s) (count={true_zero_n}, positive_median={pos_med:.3g}); retained for human verification"
                        )
                if pos_med > 0 and max(pos_vals) / pos_med > 50.0:
                    scale_anomalies.append(
                        f"Order-of-magnitude upper jump (max={max(pos_vals):.4g} vs pos_median={pos_med:.4g})"
                    )
            distinct_n = len({round(v, 9) for v in num_vals})
            sample_cats: list[str] = []
        else:
            counts = Counter(cat_vals)
            distinct_n = len(counts)
            sample_cats = [k for k, _ in counts.most_common(12)]

        return ColumnProfile(
            name=col,
            inferred_role=role,
            declared_unit=unit,
            unit_source=unit_source,
            total_rows=len(rows),
            valid_n=valid_n,
            missing_n=missing_n,
            sql_null_n=sql_null_n,
            empty_str_n=empty_str_n,
            missing_token_n=missing_tok_n,
            below_lod_n=below_lod_n,
            true_zero_n=true_zero_n,
            text_numeric_n=text_num_n if any(isinstance(r.get(col), str) for r in rows) else 0,
            sentinel_n=sentinel_n,
            distinct_n=distinct_n,
            numeric_values=num_vals if is_numeric else [],
            numeric_row_indices=num_idxs if is_numeric else [],
            outliers=outliers,
            scale_anomalies=scale_anomalies,
            sample_categories=sample_cats,
            missing_locators=miss_locs,
            below_lod_locators=lod_locs,
            true_zero_locators=zero_locs,
            outlier_locators=out_locs,
        )

    @staticmethod
    def _tag_uci_provenance(tbl: TableSnapshot) -> None:
        cols_low = " ".join(c.lower() for c in tbl.columns)
        tlow = f"{tbl.table_id} {tbl.source_file}".lower()
        if ("cement" in cols_low and "water" in cols_low) or ("concrete" in tlow and 1000 <= tbl.row_count <= 1050):
            tbl.provenance_notes.append(
                f"Attributed UCI Concrete snapshot (observed rows={tbl.row_count}; canonical N=1030); do not relabel legacy paper baselines."
            )
        if ("sepal" in cols_low and "petal" in cols_low) or "iris" in tlow:
            bezdek_hint = "bezdek" in tlow
            if not bezdek_hint and tbl.row_count >= 38:
                # Check row 38 (0-based 37) for Bezdek Iris variant (4.9, 3.6, 1.4, 0.1) vs Fisher (4.9, 3.1, 1.5, 0.1)
                r37 = tbl.rows[37]
                vals = [str(v) for v in r37.values()]
                if any("3.6" in v for v in vals) and any("1.4" in v for v in vals):
                    bezdek_hint = True
            variant_tag = "explicit Iris-Bezdek source variant" if bezdek_hint else "Iris snapshot (verify Bezdek vs Fisher variant)"
            tbl.provenance_notes.append(
                f"Attributed UCI {variant_tag} (observed rows={tbl.row_count}, exact_dups={len(tbl.exact_duplicate_indices)})."
            )
        if ("flavanoids" in cols_low or "proline" in cols_low) or ("wine" in tlow and 170 <= tbl.row_count <= 185):
            tbl.provenance_notes.append(
                f"Attributed UCI Wine cultivar snapshot (observed rows={tbl.row_count}; canonical N=178)."
            )


def emit_profile_artifacts(bundle: SniffResult, work_dir: Path) -> tuple[Path, Path]:
    work_dir.mkdir(parents=True, exist_ok=True)
    snap_path = work_dir / "schema_snapshot.json"
    prof_path = work_dir / "dataset_profile.md"

    snap_obj = {
        "input_state": bundle.input_state,
        "case_id": bundle.case_id,
        "contract_keys": bundle.contract_keys,
        "contract_fields": bundle.contract_fields,
        "declared_paths": bundle.declared_paths,
        "status_enum": bundle.status_enum,
        "expected_report_path": bundle.expected_report_path,
        "input_manifest": bundle.input_manifest,
        "sqlite_reports": [r.to_public_dict() for r in bundle.sqlite_reports],
        "tables": [t.to_summary_dict() for t in bundle.tables],
        "warnings": bundle.warnings,
        "missing_reasons": bundle.missing_reasons,
    }
    snap_path.write_text(json.dumps(snap_obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        f"# Dataset & Schema Profile (`{bundle.case_id}`)",
        f"- **input_state**: `{bundle.input_state}` | **tables**: {len(bundle.tables)} | **sqlite_dbs**: {len(bundle.sqlite_reports)}",
        f"- **output_contract root keys**: `{bundle.contract_keys}`",
        f"- **declared_paths**: `{bundle.declared_paths}` | **status enum**: `{bundle.status_enum or ['complete/success (default)']}` | **report_path**: `{bundle.expected_report_path}`",
        "",
        "## Input Files (Full 64-Char SHA-256)",
    ]
    for item in bundle.input_manifest:
        lines.append(f"- `{item['file']}` ({item['role']}, {item['bytes']} B, sha256=`{item['sha256']}`)")

    if bundle.sqlite_reports:
        lines.append("\n## SQLite Read-Only Schema & Storage Audit")
        for sr in bundle.sqlite_reports:
            lines.append(
                f"- `{sr.filename}`: tables={sr.tables}, views={sr.views}, fk_violations={sr.fk_violation_count}, "
                f"joined={sr.joined_tables}, queries_logged={len(sr.sql_queries_logged)}"
            )
            for tname, pks in sr.primary_keys.items():
                if pks:
                    lines.append(f"  - PK `{tname}`: {pks}")
            for tname, fks in sr.foreign_keys.items():
                if fks:
                    lines.append(f"  - FK `{tname}`: {fks}")

    for tbl in bundle.tables:
        lines.append(f"\n## Table `{tbl.table_id}` (`{tbl.source_file}`, {tbl.source_kind})")
        lines.append(
            f"- rows={tbl.row_count}, cols={len(tbl.columns)}, complete_case_n={tbl.complete_case_n}, "
            f"exact_dups={len(tbl.exact_duplicate_indices)}, key_col={tbl.key_column}, key_dups={len(tbl.key_duplicate_indices)}"
        )
        lines.append(
            f"- group_candidates={tbl.group_candidates} | numeric_candidates={tbl.numeric_candidates[:10]} | paired={tbl.paired_candidates}"
        )
        for note in tbl.provenance_notes:
            lines.append(f"- provenance: {note}")
        lines.append("| Column | Role | Unit | Valid | Missing | <LOD | True0 | TextNum | Outliers(IQR/MAD) | Flags |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|")
        for col, cp in tbl.column_profiles.items():
            out_txt = (
                f"{len(cp.outliers.tukey_indices)}/{len(cp.outliers.mad_indices)}" if cp.outliers else "-"
            )
            u_txt = f"{cp.declared_unit} ({cp.unit_source})" if cp.declared_unit else "unstated"
            fl_txt = "; ".join(cp.scale_anomalies) if cp.scale_anomalies else "-"
            lines.append(
                f"| `{col}` | {cp.inferred_role} | {u_txt} | {cp.valid_n} | {cp.missing_n} | "
                f"{cp.below_lod_n} | {cp.true_zero_n} | {cp.text_numeric_n} | {out_txt} | {fl_txt} |"
            )

    if bundle.warnings:
        lines.append("\n## Sniffer Warnings")
        for w in bundle.warnings:
            lines.append(f"- {w}")

    prof_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return prof_path, snap_path
