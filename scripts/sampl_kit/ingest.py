"""Clean-room multi-format ingestion and dirty-SQLite profiling."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import sqlite3
import zipfile
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET

MISSING_TOKENS = frozenset({"", "na", "n/a", "null", "none", "nan", "missing", ".", "-", "--"})
LOD_PATTERN = re.compile(r"^\s*(?:<|<=|nd\b|blq\b|bdl\b)", re.IGNORECASE)
NUM_PATTERN = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$")
UNIT_HINT_RE = re.compile(r"[\(\[]([^()\[\]]{1,16})[\)\]]")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_float(val: Any) -> float | None:
    if isinstance(val, bool) or val is None:
        return None
    if isinstance(val, (int, float)):
        f = float(val)
        return None if (math.isnan(f) or math.isinf(f)) else f
    s = str(val).strip().replace(",", "")
    if not s or s.lower() in MISSING_TOKENS or LOD_PATTERN.match(s):
        return None
    if NUM_PATTERN.match(s):
        f = float(s)
        return None if (math.isnan(f) or math.isinf(f)) else f
    return None


def quantile(sorted_vals: list[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return float("nan")
    if n == 1:
        return sorted_vals[0]
    pos = (n - 1) * max(0.0, min(1.0, q))
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return sorted_vals[lo] + frac * (sorted_vals[hi] - sorted_vals[lo])


def _read_xlsx_stdlib(path: Path) -> list[tuple[str, list[dict[str, Any]]]]:
    tables: list[tuple[str, list[dict[str, Any]]]] = []
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path, "r") as zf:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall(".//m:si", ns):
                shared.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
        sheet_names = sorted(n for n in zf.namelist() if re.match(r"xl/worksheets/sheet\d+\.xml$", n))
        for idx, sname in enumerate(sheet_names, 1):
            sroot = ET.fromstring(zf.read(sname))
            rows_raw: list[list[Any]] = []
            for row in sroot.findall(".//m:sheetData/m:row", ns):
                vals: list[Any] = []
                for cell in row.findall("m:c", ns):
                    t = cell.attrib.get("t", "")
                    v_el = cell.find("m:v", ns)
                    if v_el is None or v_el.text is None:
                        vals.append(None)
                    elif t == "s":
                        si = int(v_el.text)
                        vals.append(shared[si] if 0 <= si < len(shared) else v_el.text)
                    else:
                        vals.append(v_el.text)
                if any(v is not None and str(v).strip() != "" for v in vals):
                    rows_raw.append(vals)
            if len(rows_raw) >= 2:
                headers = [str(h or f"col_{i}").strip() for i, h in enumerate(rows_raw[0], 1)]
                recs = [
                    {headers[i]: (r[i] if i < len(r) else None) for i in range(len(headers))}
                    for r in rows_raw[1:]
                ]
                tables.append((f"{path.stem}_sheet{idx}", recs))
    return tables


@dataclass
class ColumnAudit:
    name: str
    inferred_kind: str
    unit: str
    unit_state: str
    n_total: int
    n_valid: int
    n_missing: int
    n_lod: int
    n_true_zero: int
    n_text_numeric: int
    outlier_iqr_indices: list[int] = field(default_factory=list)
    outlier_mad_indices: list[int] = field(default_factory=list)
    typeof_counts: dict[str, int] = field(default_factory=dict)


@dataclass
class DatasetFrame:
    name: str
    source_file: str
    columns: list[str]
    rows: list[dict[str, Any]]
    column_audits: dict[str, ColumnAudit] = field(default_factory=dict)
    duplicate_row_indices: list[int] = field(default_factory=list)
    duplicate_key_indices: list[int] = field(default_factory=list)
    key_columns: list[str] = field(default_factory=list)
    primary_keys: list[str] = field(default_factory=list)
    foreign_keys: list[dict[str, Any]] = field(default_factory=list)
    sqlite_object_type: str | None = None
    is_sqlite: bool = False


@dataclass
class IngestBundle:
    input_path: Path
    input_state: str  # ok | empty | missing
    case_id: str
    title: str
    task_text: str
    case_spec: dict[str, Any]
    contract: dict[str, Any]
    field_dictionary: dict[str, Any]
    frames: list[DatasetFrame] = field(default_factory=list)
    sqlite_errors: list[dict[str, str]] = field(default_factory=list)
    sql_log: list[str] = field(default_factory=list)
    file_hashes: dict[str, str] = field(default_factory=dict)
    parse_warnings: list[str] = field(default_factory=list)
    attribution: str | None = None


_UNIT_SUFFIXES: tuple[tuple[str, str], ...] = (
    ("_mg_kg", "mg/kg"),
    ("_ug_kg", "ug/kg"),
    ("_mg_l", "mg/L"),
    ("_ug_l", "ug/L"),
    ("_g_kg", "g/kg"),
    ("_g_l", "g/L"),
    ("_kcycles", "kcycles"),
    ("_cycles", "cycles"),
    ("cycle_life", "cycles"),
    ("_percent", "%"),
    ("_pct", "%"),
    ("_mpa", "MPa"),
    ("_kpa", "kPa"),
    ("_pa", "Pa"),
    ("_ppm", "ppm"),
    ("_ppb", "ppb"),
    ("_mah", "mAh"),
    ("_wh", "Wh"),
    ("_mv", "mV"),
    ("_degc", "degC"),
    ("_celsius", "degC"),
    ("_um", "um"),
    ("_mm", "mm"),
    ("_cm", "cm"),
    ("_kg", "kg"),
    ("_mg", "mg"),
    ("_ug", "ug"),
    ("_ms", "ms"),
    ("_sec", "s"),
    ("_hr", "h"),
    ("_days", "days"),
)


def _lookup_dict_unit(col: str, field_dict: dict[str, Any]) -> str | None:
    if not field_dict:
        return None
    low_col = col.lower()
    entry = field_dict.get(col)
    if entry is None:
        for k, v in field_dict.items():
            if isinstance(k, str) and k.lower() == low_col:
                entry = v
                break
    if isinstance(entry, dict):
        for uk in ("unit", "units", "uom", "measure_unit"):
            uv = entry.get(uk)
            if isinstance(uv, str) and uv.strip() and uv.strip().lower() not in ("none", "null", "unknown", "unstated"):
                return uv.strip()
        desc = str(entry.get("description") or "")
        dm = UNIT_HINT_RE.search(desc)
        if dm:
            return dm.group(1).strip()
    if isinstance(entry, str) and entry.strip():
        return entry.strip()
    return None


def _detect_unit(col: str, field_dict: dict[str, Any]) -> tuple[str, str]:
    du = _lookup_dict_unit(col, field_dict)
    if du:
        return du, "reported"
    m = UNIT_HINT_RE.search(col)
    if m:
        return m.group(1).strip(), "reported"
    low = col.lower()
    for suf, u in _UNIT_SUFFIXES:
        if low.endswith(suf) or (suf == "cycle_life" and suf in low):
            return u, "reported"
    return "unstated", "not_reported"


def _audit_frame(df: DatasetFrame, field_dict: dict[str, Any], hint_keys: list[str]) -> None:
    if not df.rows:
        return
    if not df.columns:
        seen_c: list[str] = []
        for r in df.rows:
            for k in r.keys():
                if k not in seen_c:
                    seen_c.append(k)
        df.columns = seen_c

    seen_rows: dict[tuple[Any, ...], int] = {}
    for i, r in enumerate(df.rows):
        sig = tuple(None if r.get(c) is None else str(r.get(c)).strip() for c in df.columns)
        if sig in seen_rows:
            df.duplicate_row_indices.append(i)
        else:
            seen_rows[sig] = i

    kcols = [c for c in (df.primary_keys or hint_keys) if c in df.columns]
    if not kcols:
        for c in df.columns:
            if c.lower() in ("id", "sample_id", "specimen_id", "record_id", "row_id", "cell_id"):
                kcols = [c]
                break
    df.key_columns = kcols
    if kcols:
        seen_k: dict[tuple[str, ...], int] = {}
        for i, r in enumerate(df.rows):
            ks = tuple("" if r.get(c) is None else str(r.get(c)).strip() for c in kcols)
            if any(ks):
                if ks in seen_k:
                    df.duplicate_key_indices.append(i)
                else:
                    seen_k[ks] = i

    for col in df.columns:
        vals = [r.get(col) for r in df.rows]
        n_miss = n_lod = n_zero = n_txt_num = 0
        nums: list[tuple[int, float]] = []
        tcounts: Counter[str] = Counter()
        for i, v in enumerate(vals):
            if v is None:
                n_miss += 1
                tcounts["null"] += 1
                continue
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                if math.isnan(float(v)) or math.isinf(float(v)):
                    n_miss += 1
                    tcounts["null"] += 1
                else:
                    fv = float(v)
                    nums.append((i, fv))
                    if fv == 0.0:
                        n_zero += 1
                    tcounts["integer" if isinstance(v, int) else "real"] += 1
                continue
            s = str(v).strip()
            if s.lower() in MISSING_TOKENS:
                n_miss += 1
                tcounts["missing_token"] += 1
            elif LOD_PATTERN.match(s):
                n_lod += 1
                tcounts["lod_text"] += 1
            else:
                fv = parse_float(s)
                if fv is not None:
                    n_txt_num += 1
                    nums.append((i, fv))
                    if fv == 0.0:
                        n_zero += 1
                    tcounts["text_numeric"] += 1
                else:
                    tcounts["text"] += 1

        n_nonmiss = len(vals) - n_miss - n_lod
        is_numeric = len(nums) >= max(3, int(0.6 * max(1, n_nonmiss)))
        unit, ustate = _detect_unit(col, field_dict) if is_numeric else ("not_applicable", "not_applicable")
        iqr_out: list[int] = []
        mad_out: list[int] = []
        if is_numeric and len(nums) >= 4:
            svals = sorted(x for _, x in nums)
            q1, q3 = quantile(svals, 0.25), quantile(svals, 0.75)
            iqr = q3 - q1
            if iqr > 0:
                lo, hi = q1 - 1.5 * iqr, q3 + 1.5 * iqr
                iqr_out = [idx for idx, x in nums if x < lo or x > hi]
            med = quantile(svals, 0.5)
            mad = quantile(sorted(abs(x - med) for x in svals), 0.5)
            if mad > 0:
                mad_out = [idx for idx, x in nums if abs(0.6745 * (x - med) / mad) > 3.5]

        kind = "numeric" if is_numeric else "categorical"
        if is_numeric and len({x for _, x in nums}) <= 2 and col.lower() in ("group", "arm", "class", "label"):
            kind = "categorical"
        df.column_audits[col] = ColumnAudit(
            name=col,
            inferred_kind=kind,
            unit=unit,
            unit_state=ustate,
            n_total=len(vals),
            n_valid=len(nums) if is_numeric else n_nonmiss,
            n_missing=n_miss,
            n_lod=n_lod,
            n_true_zero=n_zero,
            n_text_numeric=n_txt_num,
            outlier_iqr_indices=iqr_out,
            outlier_mad_indices=mad_out,
            typeof_counts=dict(tcounts),
        )


def _load_sqlite(path: Path, bundle: IngestBundle) -> list[DatasetFrame]:
    frames: list[DatasetFrame] = []
    uri_candidates = [
        f"file:{path.as_posix()}?mode=ro",
        f"file:{path.as_posix()}?mode=ro&immutable=1",
    ]
    conn: sqlite3.Connection | None = None
    last_err: sqlite3.DatabaseError | None = None
    for uri in uri_candidates:
        try:
            conn = sqlite3.connect(uri, uri=True, timeout=5.0)
            conn.row_factory = sqlite3.Row
            conn.execute("SELECT name FROM sqlite_master LIMIT 1").fetchall()
            break
        except sqlite3.DatabaseError as exc:
            last_err = exc
            if conn is not None:
                try:
                    conn.close()
                except sqlite3.DatabaseError:
                    pass
                conn = None

    if conn is None:
        bundle.sqlite_errors.append(
            {
                "file": path.name,
                "error_type": type(last_err).__name__ if last_err else "DatabaseError",
                "detail": str(last_err) if last_err else "Unable to open SQLite database read-only",
            }
        )
        return frames

    try:
        sql_list = "SELECT name, type FROM sqlite_master WHERE type IN ('table','view') AND name NOT LIKE 'sqlite_%' ORDER BY type, name"
        bundle.sql_log.append(f"{path.name}: {sql_list}")
        objects = conn.execute(sql_list).fetchall()
        for obj in objects:
            tname, otype = str(obj["name"]), str(obj["type"])
            qt = '"' + tname.replace('"', '""') + '"'
            try:
                pks: list[str] = []
                fks: list[dict[str, Any]] = []
                if otype == "table":
                    for pr in conn.execute(f"PRAGMA table_info({qt})").fetchall():
                        if int(pr["pk"] or 0) > 0:
                            pks.append(str(pr["name"]))
                    for fr in conn.execute(f"PRAGMA foreign_key_list({qt})").fetchall():
                        fks.append(
                            {
                                "from": str(fr["from"]),
                                "table": str(fr["table"]),
                                "to": str(fr["to"]),
                            }
                        )
                q_sel = f"SELECT * FROM {qt} LIMIT 5000"
                bundle.sql_log.append(f"{path.name}: {q_sel}")
                cur = conn.execute(q_sel)
                cols = [d[0] for d in (cur.description or [])]
                rows = [dict(r) for r in cur.fetchall()]
                frames.append(
                    DatasetFrame(
                        name=tname,
                        source_file=path.name,
                        columns=cols,
                        rows=rows,
                        primary_keys=pks,
                        foreign_keys=fks,
                        sqlite_object_type=otype,
                        is_sqlite=True,
                    )
                )
            except sqlite3.DatabaseError as exc:
                bundle.sqlite_errors.append(
                    {"file": path.name, "object": tname, "error_type": type(exc).__name__, "detail": str(exc)}
                )
    finally:
        try:
            conn.close()
        except sqlite3.DatabaseError:
            pass
    return frames


def _load_csv_like(path: Path, delim: str) -> DatasetFrame | None:
    try:
        raw = path.read_text(encoding="utf-8-sig", errors="replace")
    except OSError:
        return None
    if not raw.strip():
        return None
    reader = csv.DictReader(raw.splitlines(), delimiter=delim)
    if not reader.fieldnames:
        return None
    cols = [c.strip() for c in reader.fieldnames if c is not None]
    rows: list[dict[str, Any]] = []
    for row in reader:
        if row is None:
            continue
        rows.append({(k.strip() if k else ""): v for k, v in row.items() if k is not None})
    return DatasetFrame(name=path.stem, source_file=path.name, columns=cols, rows=rows)


def _detect_attribution(frames: list[DatasetFrame]) -> str | None:
    for df in frames:
        n = len(df.rows)
        low_cols = {c.lower() for c in df.columns}
        if n == 1030 and any("cement" in c for c in low_cols) and any("compressive" in c or "strength" in c for c in low_cols):
            return "UCI Concrete Compressive Strength snapshot (n=1030)"
        if n == 150 and any("sepal" in c for c in low_cols) and any("petal" in c for c in low_cols):
            return "Iris-Bezdek source variant snapshot (n=150)"
        if n == 178 and any("alcohol" in c for c in low_cols) and any("flavanoid" in c or "proline" in c for c in low_cols):
            return "UCI Wine dataset snapshot (n=178)"
    return None


def ingest_input(target: Path) -> IngestBundle:
    if not target.exists():
        return IngestBundle(
            input_path=target,
            input_state="missing",
            case_id="missing-input",
            title="Missing input path",
            task_text="",
            case_spec={},
            contract={},
            field_dictionary={},
        )

    base_dir = target.parent if target.is_file() else target
    spec_file: Path | None = None
    if target.is_file() and target.suffix.lower() == ".json":
        spec_file = target
    else:
        for cand in ("case.json", "input.json"):
            p = base_dir / cand
            if p.is_file():
                spec_file = p
                break

    case_spec: dict[str, Any] = {}
    if spec_file is not None:
        try:
            loaded = json.loads(spec_file.read_text(encoding="utf-8-sig"))
            if isinstance(loaded, dict):
                case_spec = loaded
        except (OSError, json.JSONDecodeError) as exc:
            return IngestBundle(
                input_path=target,
                input_state="empty",
                case_id=spec_file.stem,
                title="Unreadable case specification",
                task_text=str(exc),
                case_spec={},
                contract={},
                field_dictionary={},
                parse_warnings=[f"JSON parse failed for {spec_file.name}: {exc}"],
            )

    if spec_file is not None and not case_spec and not any(
        f.suffix.lower() in {".csv", ".tsv", ".db", ".sqlite", ".sqlite3", ".xlsx"} for f in base_dir.iterdir() if f.is_file()
    ):
        return IngestBundle(
            input_path=target,
            input_state="empty",
            case_id="empty-input",
            title="Empty case specification",
            task_text="",
            case_spec={},
            contract={},
            field_dictionary={},
        )

    raw_contract = case_spec.get("output_contract")
    contract = raw_contract if isinstance(raw_contract, dict) else {}
    case_id = str(case_spec.get("case_id") or case_spec.get("id") or base_dir.name or "case-auto")
    title = str(case_spec.get("title") or case_id)
    task_text = str(case_spec.get("task_instruction") or case_spec.get("task") or "")
    task_md = base_dir / "task.md"
    if task_md.is_file():
        task_text = (task_text + "\n" + task_md.read_text(encoding="utf-8", errors="replace")[:4000]).strip()

    field_dict: dict[str, Any] = {}
    for dn in ("field_dictionary.json", "data_dictionary.json", "schema.json"):
        dp = base_dir / dn
        if dp.is_file():
            try:
                raw_d = json.loads(dp.read_text(encoding="utf-8-sig"))
                if isinstance(raw_d, dict):
                    container = None
                    for ck in ("fields", "columns", "variables"):
                        if ck in raw_d and isinstance(raw_d[ck], (dict, list)):
                            container = raw_d[ck]
                            break
                    target_d = container if container is not None else raw_d
                    if isinstance(target_d, dict):
                        field_dict.update(target_d)
                    elif isinstance(target_d, list):
                        for item in target_d:
                            if isinstance(item, dict):
                                cname = item.get("name") or item.get("column") or item.get("field")
                                if isinstance(cname, str) and cname.strip():
                                    field_dict[cname.strip()] = item
                elif isinstance(raw_d, list):
                    for item in raw_d:
                        if isinstance(item, dict):
                            cname = item.get("name") or item.get("column") or item.get("field")
                            if isinstance(cname, str) and cname.strip():
                                field_dict[cname.strip()] = item
            except (OSError, json.JSONDecodeError):
                pass

    bundle = IngestBundle(
        input_path=target,
        input_state="ok",
        case_id=case_id,
        title=title,
        task_text=task_text,
        case_spec=case_spec,
        contract=contract,
        field_dictionary=field_dict,
    )

    hint_keys = [str(x) for x in case_spec.get("key_columns", []) if isinstance(x, str)]
    data_files = sorted(p for p in base_dir.iterdir() if p.is_file() and not p.name.startswith("."))

    for fp in data_files:
        try:
            bundle.file_hashes[fp.name] = sha256_file(fp)
        except OSError:
            continue
        suf = fp.suffix.lower()
        if suf in {".db", ".sqlite", ".sqlite3"}:
            bundle.frames.extend(_load_sqlite(fp, bundle))
        elif suf == ".csv":
            fr = _load_csv_like(fp, ",")
            if fr and fr.rows:
                bundle.frames.append(fr)
        elif suf == ".tsv":
            fr = _load_csv_like(fp, "\t")
            if fr and fr.rows:
                bundle.frames.append(fr)
        elif suf == ".xlsx":
            try:
                for tname, recs in _read_xlsx_stdlib(fp):
                    cols = list(recs[0].keys()) if recs else []
                    bundle.frames.append(DatasetFrame(name=tname, source_file=fp.name, columns=cols, rows=recs))
            except (OSError, zipfile.BadZipFile, ET.ParseError) as exc:
                bundle.parse_warnings.append(f"XLSX read failed for {fp.name}: {exc}")
        elif suf == ".json" and fp.name not in {"case.json", "input.json", "field_dictionary.json", "data_dictionary.json", "schema.json"}:
            try:
                obj = json.loads(fp.read_text(encoding="utf-8-sig"))
                if isinstance(obj, list) and obj and isinstance(obj[0], dict):
                    bundle.frames.append(DatasetFrame(name=fp.stem, source_file=fp.name, columns=list(obj[0].keys()), rows=obj))
                elif isinstance(obj, dict) and isinstance(obj.get("records"), list) and obj["records"] and isinstance(obj["records"][0], dict):
                    recs = obj["records"]
                    bundle.frames.append(DatasetFrame(name=fp.stem, source_file=fp.name, columns=list(recs[0].keys()), rows=recs))
            except (OSError, json.JSONDecodeError):
                pass

    # Support inline records embedded inside case.json / input.json
    if not bundle.frames:
        for key in ("records", "rows", "data"):
            val = case_spec.get(key)
            if isinstance(val, list) and val and isinstance(val[0], dict):
                bundle.frames.append(
                    DatasetFrame(name=f"{case_id}_inline", source_file=spec_file.name if spec_file else "inline", columns=list(val[0].keys()), rows=val)
                )
                break

    for fr in bundle.frames:
        _audit_frame(fr, field_dict, hint_keys)

    if not bundle.frames and not bundle.sqlite_errors:
        bundle.input_state = "empty"

    bundle.attribution = _detect_attribution(bundle.frames)
    return bundle
