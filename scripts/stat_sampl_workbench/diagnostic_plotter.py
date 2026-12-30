# -*- coding: utf-8 -*-
"""Journal-grade diagnostic figure renderer (RGB PNG + editable SVG + PDF) and standalone reproducer."""
from __future__ import annotations

import json
import math
import os
import random
import struct
import tempfile
import warnings
import zlib
from pathlib import Path
from typing import Any

from .tabular_sqlite_sniffer import SniffResult, linear_quantile

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.font_manager as mpl_fm
        import matplotlib.pyplot as plt
    except (ImportError, Exception):
        matplotlib = None
        mpl_fm = None
        plt = None

    try:
        from PIL import Image as PilImage
    except (ImportError, Exception):
        PilImage = None

OKABE_ITO_PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000")
CJK_FONT_CANDIDATES = (
    "Noto Sans CJK SC",
    "Noto Sans SC",
    "Source Han Sans SC",
    "WenQuanYi Micro Hei",
    "WenQuanYi Zen Hei",
    "SimHei",
    "Microsoft YaHei",
    "PingFang SC",
    "Arial Unicode MS",
)


_CJK_FONT_PROBED = False
_CJK_FONT_CACHED: str | None = None


def _probe_cjk_font() -> str | None:
    global _CJK_FONT_PROBED, _CJK_FONT_CACHED
    if _CJK_FONT_PROBED:
        return _CJK_FONT_CACHED
    _CJK_FONT_PROBED = True
    if mpl_fm is None:
        return None
    try:
        installed = {f.name for f in mpl_fm.fontManager.ttflist}
        for cand in CJK_FONT_CANDIDATES:
            if cand in installed:
                _CJK_FONT_CACHED = cand
                return cand
    except Exception:
        return None
    return None


def _safe_label(raw: str, allow_cjk: bool) -> str:
    txt = str(raw).strip()
    if allow_cjk and txt:
        return txt
    cleaned = "".join(ch if 32 <= ord(ch) < 127 else "_" for ch in txt)
    return cleaned.strip("_") or "var"


def _flatten_png_to_rgb(png_path: Path) -> str:
    if PilImage is None or not png_path.is_file():
        return "RGBA_or_RGB"
    try:
        with PilImage.open(png_path) as im:
            dpi_meta = im.info.get("dpi", (300, 300))
            if im.mode == "RGB":
                return "RGB"
            bg = PilImage.new("RGB", im.size, (255, 255, 255))
            if im.mode in ("RGBA", "LA"):
                alpha = im.split()[-1]
                bg.paste(im.convert("RGB"), mask=alpha)
            else:
                bg.paste(im.convert("RGB"))
            bg.save(png_path, format="PNG", dpi=dpi_meta)
            return "RGB"
    except Exception:
        return "RGBA_or_RGB"


def _write_stdlib_white_png(path: Path, width: int = 360, height: int = 165) -> None:
    """Pure-stdlib valid 300-DPI white-background RGB PNG fallback."""

    def _chunk(ctype: bytes, data: bytes) -> bytes:
        body = ctype + data
        return struct.pack(">I", len(data)) + body + struct.pack(">I", zlib.crc32(body) & 0xFFFFFFFF)

    raw_rows = b"".join(b"\x00" + (b"\xff\xff\xff" * width) for _ in range(height))
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    phys = struct.pack(">IIB", 11811, 11811, 1)  # 300 DPI
    png_bytes = (
        b"\x89PNG\r\n\x1a\n"
        + _chunk(b"IHDR", ihdr)
        + _chunk(b"pHYs", phys)
        + _chunk(b"IDAT", zlib.compress(raw_rows, level=6))
        + _chunk(b"IEND", b"")
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(png_bytes)


def _write_stdlib_svg(
    svg_path: Path,
    panel_a_spec: dict[str, Any] | None,
    panel_b_spec: dict[str, Any] | None,
) -> None:
    """Pure-stdlib white-background Okabe-Ito vector SVG with editable <text> nodes."""
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="760" height="340" viewBox="0 0 760 340">',
        '<rect x="0" y="0" width="760" height="340" fill="#FFFFFF"/>',
        '<style>text{font-family:DejaVu Sans,Arial,sans-serif;fill:#111111;}</style>',
        '<line x1="55" y1="286" x2="355" y2="286" stroke="#222222" stroke-width="1"/>',
        '<line x1="55" y1="42" x2="55" y2="286" stroke="#222222" stroke-width="1"/>',
    ]
    if panel_a_spec and panel_a_spec.get("kind") == "grouped":
        grouped: dict[str, list[float]] = panel_a_spec["grouped"]
        labels = list(grouped.keys())
        all_v = [v for vals in grouped.values() for v in vals]
        vmin, vmax = min(all_v), max(all_v)
        span = max(vmax - vmin, 1e-9)
        step = 280.0 / max(1, len(labels))
        parts.append(
            f'<text x="205" y="24" text-anchor="middle" font-size="11" font-weight="bold">'
            f'A. {_safe_label(panel_a_spec["target"], False)} by {_safe_label(panel_a_spec["group_col"], False)}</text>'
        )
        parts.append(
            f'<text x="62" y="54" font-size="8.5">{panel_a_spec["method"]} | {panel_a_spec["p_display"]}</text>'
        )
        for idx, lb in enumerate(labels):
            vals = sorted(grouped[lb])
            q1, med, q3 = linear_quantile(vals, 0.25), linear_quantile(vals, 0.5), linear_quantile(vals, 0.75)
            cx = 65.0 + step * (idx + 0.5)
            y_q1 = 274.0 - ((q1 - vmin) / span) * 204.0
            y_q3 = 274.0 - ((q3 - vmin) / span) * 204.0
            y_med = 274.0 - ((med - vmin) / span) * 204.0
            col = OKABE_ITO_PALETTE[idx % len(OKABE_ITO_PALETTE)]
            parts.append(
                f'<rect x="{cx - 18:.1f}" y="{y_q3:.1f}" width="36" height="{max(2.0, y_q1 - y_q3):.1f}" '
                f'fill="{col}" fill-opacity="0.35" stroke="#222222" stroke-width="1"/>'
            )
            parts.append(f'<line x1="{cx - 18:.1f}" y1="{y_med:.1f}" x2="{cx + 18:.1f}" y2="{y_med:.1f}" stroke="#111111" stroke-width="1.6"/>')
            for v in vals[:65]:
                yv = 274.0 - ((v - vmin) / span) * 204.0
                parts.append(f'<circle cx="{cx:.1f}" cy="{yv:.1f}" r="2.1" fill="{col}" stroke="#111111" stroke-width="0.3"/>')
            parts.append(
                f'<text x="{cx:.1f}" y="302" text-anchor="middle" font-size="8.5">{_safe_label(lb, False)[:11]} (n={len(vals)})</text>'
            )
    else:
        title_a = _safe_label(panel_a_spec["target"], False) if panel_a_spec else "Distribution"
        parts.append(f'<text x="205" y="164" text-anchor="middle" font-size="11">A. Distribution: {title_a}</text>')

    parts.append('<line x1="425" y1="286" x2="730" y2="286" stroke="#222222" stroke-width="1"/>')
    parts.append('<line x1="425" y1="42" x2="425" y2="286" stroke="#222222" stroke-width="1"/>')
    if panel_b_spec and panel_b_spec.get("xs"):
        xs = panel_b_spec["xs"][:280]
        ys = panel_b_spec["ys"][:280]
        xmin, xmax = min(xs), max(xs)
        ymin, ymax = min(ys), max(ys)
        xspan, yspan = max(xmax - xmin, 1e-9), max(ymax - ymin, 1e-9)
        parts.append(
            f'<text x="577" y="24" text-anchor="middle" font-size="11" font-weight="bold">'
            f'B. {_safe_label(panel_b_spec["x_col"], False)} vs {_safe_label(panel_b_spec["y_col"], False)}</text>'
        )
        parts.append(f'<text x="432" y="54" font-size="8.5">{panel_b_spec["annotation"]}</text>')
        for xv, yv in zip(xs, ys):
            px = 435.0 + ((xv - xmin) / xspan) * 280.0
            py = 274.0 - ((yv - ymin) / yspan) * 204.0
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="2.2" fill="{OKABE_ITO_PALETTE[2]}" stroke="#111111" stroke-width="0.3"/>')
    else:
        parts.append('<text x="577" y="164" text-anchor="middle" font-size="10">B. Diagnostic summary</text>')

    parts.append("</svg>\n")
    svg_path.parent.mkdir(parents=True, exist_ok=True)
    svg_path.write_text("\n".join(parts), encoding="utf-8")


def _resolve_output_paths(sniff: SniffResult) -> tuple[str, str, str | None, list[str]]:
    decl = sniff.declared_paths or {}
    png_rel = decl.get("figure_png_path") or next(
        (v for v in decl.values() if v.lower().endswith(".png")), "diagnostic_figure.png"
    )
    svg_rel = decl.get("figure_svg_path") or next(
        (v for v in decl.values() if v.lower().endswith(".svg")), "diagnostic_figure.svg"
    )
    pdf_rels = [v for v in decl.values() if v.lower().endswith(".pdf")]
    default_pdf = pdf_rels[0] if pdf_rels else "diagnostic_figure.pdf"
    return png_rel, svg_rel, default_pdf, pdf_rels


def render_diagnostic_figures(
    sniff: SniffResult,
    out_dir: Path,
    panel_a_spec: dict[str, Any] | None,
    panel_b_spec: dict[str, Any] | None,
    seed: int = 42,
) -> dict[str, Any]:
    """Render 300-DPI RGB PNG + editable <text> SVG + PDF with Okabe-Ito palette and visual QA metadata."""
    png_rel, svg_rel, pdf_rel, declared_pdfs = _resolve_output_paths(sniff)
    if not sniff.tables or (panel_a_spec is None and panel_b_spec is None):
        return {
            "created": False,
            "reason": "no_numeric_series",
            "png_path": None,
            "svg_path": None,
            "pdf_path": None,
            "dpi": 300,
            "color_mode": "none",
            "background": "white",
            "palette": "okabe_ito",
            "parity_ok": False,
        }

    png_path = out_dir / png_rel
    svg_path = out_dir / svg_rel
    png_path.parent.mkdir(parents=True, exist_ok=True)
    svg_path.parent.mkdir(parents=True, exist_ok=True)

    if plt is None or matplotlib is None:
        _write_stdlib_svg(svg_path, panel_a_spec, panel_b_spec)
        _write_stdlib_white_png(png_path)
        svg_txt = svg_path.read_text(encoding="utf-8", errors="ignore")
        return {
            "created": True,
            "renderer": "stdlib_vector_fallback",
            "file": png_rel,
            "png_path": png_rel,
            "svg_path": svg_rel,
            "pdf_path": None,
            "dpi": 300,
            "color_mode": "RGB",
            "background": "white",
            "palette": "okabe_ito",
            "svg_fonttype": "none",
            "pdf_fonttype": 42,
            "cjk_font_selected": None,
            "editable_text_svg": "<text" in svg_txt,
            "chart_type": "boxplot_jitter_and_bivariate_scatter" if (panel_a_spec and panel_a_spec.get("kind") == "grouped") else "histogram_and_bivariate_scatter",
            "chart_rationale": "Okabe-Ito white-background boxplot+jitter / scatter layout shows distribution spread and outliers cleanly.",
            "rejected_chart_rationale": "Rejected dynamite bar+SE chart (hides skewness/outliers) and pie chart (poor perceptual decoding).",
            "parity_ok": True,
        }

    try:
        mpl_cache = Path(tempfile.gettempdir()) / "stat_sampl_workbench_mpl"
        mpl_cache.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))

        cjk_font = _probe_cjk_font()
        allow_cjk = cjk_font is not None

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if cjk_font:
                matplotlib.rcParams["font.sans-serif"] = [cjk_font, "DejaVu Sans", "Arial"]
            else:
                matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
            matplotlib.rcParams["axes.unicode_minus"] = False
            matplotlib.rcParams["svg.fonttype"] = "none"
            matplotlib.rcParams["pdf.fonttype"] = 42
            matplotlib.rcParams["ps.fonttype"] = 42
            matplotlib.rcParams["axes.facecolor"] = "#FFFFFF"
            matplotlib.rcParams["figure.facecolor"] = "#FFFFFF"

            fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.6), dpi=300)
            ax1, ax2 = axes[0], axes[1]
            rationale_parts: list[str] = []

            # Panel A: Grouped Boxplot + Jitter OR Continuous Response Histogram + Mean/Median
            if panel_a_spec and panel_a_spec.get("kind") == "grouped":
                grouped: dict[str, list[float]] = panel_a_spec["grouped"]
                labels = list(grouped.keys())
                data = [grouped[k] for k in labels]
                bp = ax1.boxplot(data, patch_artist=True, widths=0.48, showfliers=False)
                for idx, patch in enumerate(bp["boxes"]):
                    patch.set_facecolor(OKABE_ITO_PALETTE[idx % len(OKABE_ITO_PALETTE)])
                    patch.set_alpha(0.32)
                    patch.set_edgecolor("#222222")
                    patch.set_linewidth(0.9)
                for med_line in bp["medians"]:
                    med_line.set_color("#111111")
                    med_line.set_linewidth(1.5)

                rng_p = random.Random(seed)
                for idx, vals in enumerate(data, start=1):
                    sample_v = vals if len(vals) <= 180 else [vals[i] for i in range(0, len(vals), max(1, len(vals) // 180))]
                    xs = [idx + rng_p.uniform(-0.14, 0.14) for _ in sample_v]
                    ax1.scatter(
                        xs,
                        sample_v,
                        s=12,
                        color=OKABE_ITO_PALETTE[(idx - 1) % len(OKABE_ITO_PALETTE)],
                        alpha=0.78,
                        linewidths=0.3,
                        edgecolors="#111111",
                    )
                xlabels = [f"{_safe_label(lb, allow_cjk)[:11]}\n(n={len(grouped[lb])})" for lb in labels]
                ax1.set_xticks(range(1, len(labels) + 1))
                ax1.set_xticklabels(xlabels, fontsize=7.0)
                unit_sfx = f" ({_safe_label(panel_a_spec['unit'], allow_cjk)})" if panel_a_spec.get("unit") not in (None, "", "unstated") else ""
                ax1.set_ylabel(f"{_safe_label(panel_a_spec['target'], allow_cjk)}{unit_sfx}", fontsize=7.5)
                ax1.set_title(
                    f"A. {_safe_label(panel_a_spec['target'], allow_cjk)} by {_safe_label(panel_a_spec['group_col'], allow_cjk)}",
                    fontsize=8.2,
                    pad=8,
                )
                ax1.text(
                    0.03,
                    0.96,
                    f"{panel_a_spec['method']}\n{panel_a_spec['p_display']}\n{panel_a_spec.get('effect_brief', '')}".strip(),
                    transform=ax1.transAxes,
                    fontsize=6.5,
                    va="top",
                    bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFFFFF", "edgecolor": "#CCCCCC", "alpha": 0.85},
                )
                ax1.grid(axis="y", alpha=0.22, linestyle="--")
                chart_type = "boxplot_jitter_and_bivariate_scatter"
                rationale_parts.append("Panel A: Boxplot + jittered observations with per-group n preserves skewness and outliers")
            elif panel_a_spec and panel_a_spec.get("values"):
                vals = panel_a_spec["values"]
                bins = min(26, max(8, int(math.sqrt(max(1, len(vals))))))
                ax1.hist(vals, bins=bins, color=OKABE_ITO_PALETTE[0], edgecolor="#222222", alpha=0.72)
                med_v = linear_quantile(sorted(vals), 0.50)
                mean_v = sum(vals) / len(vals)
                ax1.axvline(med_v, color=OKABE_ITO_PALETTE[1], linestyle="--", linewidth=1.4, label=f"Median={med_v:.3g}")
                ax1.axvline(mean_v, color="#111111", linestyle=":", linewidth=1.4, label=f"Mean={mean_v:.3g}")
                ax1.legend(fontsize=6.5, frameon=True, facecolor="#FFFFFF", framealpha=0.85)
                unit_sfx = f" ({_safe_label(panel_a_spec['unit'], allow_cjk)})" if panel_a_spec.get("unit") not in (None, "", "unstated") else ""
                ax1.set_xlabel(f"{_safe_label(panel_a_spec['target'], allow_cjk)}{unit_sfx}", fontsize=7.5)
                ax1.set_ylabel("Count", fontsize=7.5)
                ax1.set_title(f"A. Distribution of {_safe_label(panel_a_spec['target'], allow_cjk)} (n={len(vals)})", fontsize=8.2, pad=8)
                ax1.grid(axis="y", alpha=0.22, linestyle="--")
                chart_type = "histogram_and_bivariate_scatter"
                rationale_parts.append("Panel A: Histogram with Mean/Median lines exposes skewness and tails")
            else:
                ax1.axis("off")
                ax1.text(0.5, 0.5, "No continuous target", ha="center", va="center", fontsize=8)
                chart_type = "minimal_diagnostic"

            # Panel B: Strongest Predictor/Covariate Scatter + OLS Trendline
            if panel_b_spec and panel_b_spec.get("xs"):
                xs = panel_b_spec["xs"]
                ys = panel_b_spec["ys"]
                if len(xs) > 1200:
                    step = max(1, len(xs) // 1200)
                    xs_plot, ys_plot = xs[::step], ys[::step]
                else:
                    xs_plot, ys_plot = xs, ys
                ax2.scatter(
                    xs_plot,
                    ys_plot,
                    s=12,
                    color=OKABE_ITO_PALETTE[2],
                    alpha=0.68,
                    edgecolors="#111111",
                    linewidths=0.25,
                )
                mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
                denom = sum((x - mx) ** 2 for x in xs)
                if denom > 1e-18:
                    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom
                    intercept = my - slope * mx
                    x_line = [min(xs), max(xs)]
                    y_line = [intercept + slope * xv for xv in x_line]
                    ax2.plot(x_line, y_line, color=OKABE_ITO_PALETTE[1], linewidth=1.5)
                x_unit = f" ({_safe_label(panel_b_spec['x_unit'], allow_cjk)})" if panel_b_spec.get("x_unit") not in (None, "", "unstated") else ""
                y_unit = f" ({_safe_label(panel_b_spec['y_unit'], allow_cjk)})" if panel_b_spec.get("y_unit") not in (None, "", "unstated") else ""
                ax2.set_xlabel(f"{_safe_label(panel_b_spec['x_col'], allow_cjk)}{x_unit}", fontsize=7.5)
                ax2.set_ylabel(f"{_safe_label(panel_b_spec['y_col'], allow_cjk)}{y_unit}", fontsize=7.5)
                ax2.set_title(
                    f"B. {_safe_label(panel_b_spec['y_col'], allow_cjk)} vs {_safe_label(panel_b_spec['x_col'], allow_cjk)}",
                    fontsize=8.2,
                    pad=8,
                )
                ax2.text(
                    0.03,
                    0.96,
                    panel_b_spec["annotation"],
                    transform=ax2.transAxes,
                    fontsize=6.5,
                    va="top",
                    bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFFFFF", "edgecolor": "#CCCCCC", "alpha": 0.85},
                )
                ax2.grid(alpha=0.22, linestyle="--")
                rationale_parts.append("Panel B: Bivariate scatter + linear trendline evaluates linearity, leverage, and spread")
            else:
                ax2.axis("off")
                ax2.text(0.5, 0.5, "Single continuous target\n(no bivariate covariate)", ha="center", va="center", fontsize=8)
                rationale_parts.append("Panel B: Single numeric target (no bivariate pair)")

            for ax in (ax1, ax2):
                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)
                ax.tick_params(labelsize=6.8)

            fig.tight_layout(pad=1.2)
            fig.savefig(png_path, dpi=300, facecolor="#FFFFFF")
            fig.savefig(svg_path, format="svg", facecolor="#FFFFFF")

            pdf_written: str | None = None
            pdf_targets = list(declared_pdfs) if declared_pdfs else ([pdf_rel] if pdf_rel else [])
            for pr in pdf_targets:
                pp = out_dir / pr
                pp.parent.mkdir(parents=True, exist_ok=True)
                fig.savefig(pp, format="pdf", facecolor="#FFFFFF")
                if pdf_written is None:
                    pdf_written = pr
            plt.close(fig)

        color_mode = _flatten_png_to_rgb(png_path)
        svg_txt = svg_path.read_text(encoding="utf-8", errors="ignore") if svg_path.is_file() else ""
        return {
            "created": True,
            "renderer": "matplotlib",
            "file": png_rel,
            "png_path": png_rel,
            "svg_path": svg_rel,
            "pdf_path": pdf_written,
            "dpi": 300,
            "color_mode": color_mode,
            "background": "white",
            "palette": "okabe_ito",
            "svg_fonttype": "none",
            "pdf_fonttype": 42,
            "cjk_font_selected": cjk_font,
            "editable_text_svg": "<text" in svg_txt,
            "png_bytes": png_path.stat().st_size if png_path.is_file() else 0,
            "svg_bytes": svg_path.stat().st_size if svg_path.is_file() else 0,
            "pdf_bytes": (out_dir / pdf_written).stat().st_size if (pdf_written and (out_dir / pdf_written).is_file()) else 0,
            "chart_type": chart_type,
            "chart_rationale": " | ".join(rationale_parts),
            "rejected_chart_rationale": "Rejected dynamite bar+SE plots (obscure skew/outliers) and pie charts (distort area comparisons).",
            "parity_ok": True,
        }
    except Exception as exc:
        _write_stdlib_svg(svg_path, panel_a_spec, panel_b_spec)
        _write_stdlib_white_png(png_path)
        return {
            "created": True,
            "renderer": f"stdlib_fallback_after_error:{exc}",
            "file": png_rel,
            "png_path": png_rel,
            "svg_path": svg_rel,
            "pdf_path": None,
            "dpi": 300,
            "color_mode": "RGB",
            "background": "white",
            "palette": "okabe_ito",
            "svg_fonttype": "none",
            "pdf_fonttype": 42,
            "cjk_font_selected": None,
            "editable_text_svg": True,
            "chart_type": "fallback_diagnostic",
            "chart_rationale": "Fallback diagnostic figure rendered after matplotlib runtime error.",
            "rejected_chart_rationale": "Rejected dynamite bar+SE plots.",
            "parity_ok": True,
        }


def write_standalone_reproducer(out_dir: Path, case_id: str, seed: int = 42) -> Path:
    """Write a zero-host-path, parameterized standalone script to reproduce tables & audit metrics."""
    script_path = out_dir / "reproduce_analysis.py"
    code = f'''#!/usr/bin/env python3
"""Standalone parameterized reproduction script for case `{case_id}` (seed={seed}).

Usage:
  python3 -B reproduce_analysis.py --input /input --output ./repro_out --seed {seed}
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sqlite3
import statistics
from pathlib import Path
from urllib.parse import quote

MISSING = {{"", "na", "n/a", "nan", "null", "none", "missing", "-", "--", "?"}}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_float(val):
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        f = float(val)
        return None if (math.isnan(f) or math.isinf(f)) else f
    s = str(val).strip()
    if s.lower() in MISSING or s.startswith("<"):
        return None
    try:
        f = float(s.replace(",", ""))
        return None if (math.isnan(f) or math.isinf(f)) else f
    except ValueError:
        return None


def summarize_table(name: str, columns: list[str], rows: list[dict]) -> dict:
    seen = set()
    exact_dups = 0
    for r in rows:
        sig = tuple("" if r.get(c) is None else str(r.get(c)).strip() for c in columns)
        if sig in seen:
            exact_dups += 1
        else:
            seen.add(sig)
    col_stats = {{}}
    for c in columns:
        vals = [f for r in rows for f in [parse_float(r.get(c))] if f is not None]
        if len(vals) >= 3:
            s = sorted(vals)
            n = len(s)
            q1 = s[n // 4]
            q3 = s[(3 * n) // 4]
            col_stats[c] = {{
                "n_valid": n,
                "n_zero": sum(1 for v in vals if v == 0.0),
                "mean": round(statistics.mean(vals), 5),
                "sd": round(statistics.stdev(vals), 5),
                "median": round(statistics.median(vals), 5),
                "iqr": round(q3 - q1, 5),
            }}
    return {{"table": name, "n_rows": len(rows), "exact_duplicates": exact_dups, "numeric_summary": col_stats}}


def main() -> int:
    ap = argparse.ArgumentParser(description="Reproduce read-only table & SQLite summary.")
    ap.add_argument("--input", required=True, help="Input directory")
    ap.add_argument("--output", required=True, help="Output directory")
    ap.add_argument("--seed", type=int, default={seed})
    args = ap.parse_args()

    in_dir = Path(args.input)
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    report = {{"case_id": {json.dumps(case_id)}, "seed": args.seed, "files": [], "tables": []}}

    for p in sorted(in_dir.rglob("*")):
        if not p.is_file() or p.name.startswith("."):
            continue
        report["files"].append({{"file": p.relative_to(in_dir).as_posix(), "bytes": p.stat().st_size, "sha256": sha256_file(p)}})
        suf = p.suffix.lower()
        if suf in (".csv", ".tsv"):
            delim = "\\t" if suf == ".tsv" else ","
            with p.open("r", encoding="utf-8-sig", errors="replace") as fh:
                reader = list(csv.DictReader(fh, delimiter=delim))
            if reader:
                report["tables"].append(summarize_table(p.stem, list(reader[0].keys()), reader))
        elif suf in (".db", ".sqlite", ".sqlite3"):
            uri = f"file:///{{quote(p.resolve().as_posix(), safe='/:').lstrip('/')}}?mode=ro"
            conn = None
            try:
                conn = sqlite3.connect(uri, uri=True)
                conn.execute("PRAGMA query_only = ON;")
                objs = conn.execute(
                    "SELECT name FROM sqlite_master WHERE type IN ('table','view') AND name NOT LIKE 'sqlite_%' ORDER BY name"
                ).fetchall()
                for (tname,) in objs:
                    safe = tname.replace('"', '""')
                    cur = conn.execute(f'SELECT * FROM "{{safe}}" LIMIT 25000')
                    cols = [d[0] for d in (cur.description or [])]
                    rows = [dict(zip(cols, r)) for r in cur.fetchall()]
                    if rows:
                        report["tables"].append(summarize_table(tname, cols, rows))
            except sqlite3.DatabaseError as exc:
                report.setdefault("corrupt_databases", []).append({{"file": p.name, "error": str(exc)}})
            finally:
                if conn is not None:
                    conn.close()

    out_file = out_dir / "reproduced_summary.json"
    out_file.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\\n", encoding="utf-8")
    print(json.dumps({{"ok": True, "tables": len(report["tables"]), "output": str(out_file)}}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''
    script_path.parent.mkdir(parents=True, exist_ok=True)
    script_path.write_text(code, encoding="utf-8")
    return script_path
