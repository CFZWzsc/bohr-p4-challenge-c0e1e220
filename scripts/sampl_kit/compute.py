"""Clean-room deterministic statistical inference, multiplicity, sensitivity, and plotting."""
from __future__ import annotations

import math
import random
import struct
import warnings
import zlib
from collections import defaultdict
from pathlib import Path
from typing import Any

from . import RNG_SEED
from .ingest import DatasetFrame, IngestBundle, parse_float, quantile

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        from scipy import stats as _sp_stats
    except (ImportError, Exception):
        _sp_stats = None
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as _plt
    except (ImportError, Exception):
        matplotlib = None
        _plt = None

PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")


def fmt_p(p: float | None) -> str:
    if p is None or math.isnan(p) or math.isinf(p):
        return "not_estimable"
    bp = max(0.0, min(1.0, float(p)))
    if bp <= 1e-15:
        return "p < 1.00e-15 (floating-point underflow boundary)"
    if bp < 0.001:
        return f"p < 0.001 (exact: {bp:.3e})"
    return f"p = {bp:.4f}"


def rpval(v: float | None) -> float | str | None:
    if v is None or math.isnan(v) or math.isinf(v):
        return None
    fv = max(0.0, min(1.0, float(v)))
    if fv <= 1e-15:
        return "<1.00e-15"
    if fv < 1e-4:
        return f"{fv:.3e}"
    return round(fv, 6)


def rnum(v: float | None, nd: int = 4) -> float | None:
    if v is None or math.isnan(v) or math.isinf(v):
        return None
    return round(float(v), nd)


# ---- Pure-stdlib probability & linear algebra ----

def _betacf(a: float, b: float, x: float) -> float:
    maxit, eps, fpmin = 120, 3e-12, 1e-30
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, maxit + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < fpmin:
            d = fpmin
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < fpmin:
            d = fpmin
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def gammaincc(a: float, x: float) -> float:
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(120):
            ap += 1.0
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-12:
                break
        return max(0.0, min(1.0, 1.0 - s * math.exp(-x + a * math.log(x) - math.lgamma(a))))
    b, c, d = x + 1.0 - a, 1e30, 1.0 / max(x + 1.0 - a, 1e-30)
    h = d
    for i in range(1, 120):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        c = b + an / c
        if abs(d) < 1e-30:
            d = 1e-30
        if abs(c) < 1e-30:
            c = 1e-30
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-12:
            break
    return max(0.0, min(1.0, math.exp(-x + a * math.log(x) - math.lgamma(a)) * h))


def t_sf_two_sided(t_val: float, df: float) -> float:
    if df <= 0.0 or math.isnan(t_val):
        return float("nan")
    x = df / (df + t_val * t_val)
    return max(1e-300, min(1.0, betainc(df / 2.0, 0.5, x)))


def f_sf(f_val: float, df1: float, df2: float) -> float:
    if f_val < 0.0 or df1 <= 0.0 or df2 <= 0.0 or math.isnan(f_val):
        return float("nan")
    if f_val == 0.0:
        return 1.0
    x = df2 / (df2 + df1 * f_val)
    return max(1e-300, min(1.0, betainc(df2 / 2.0, df1 / 2.0, x)))


def chi2_sf(x: float, df: float) -> float:
    if x < 0.0 or df <= 0.0 or math.isnan(x):
        return float("nan")
    return max(1e-300, min(1.0, gammaincc(df / 2.0, x / 2.0)))


def norm_sf2(z: float) -> float:
    return max(1e-300, min(1.0, math.erfc(abs(z) / math.sqrt(2.0))))


def t_crit_95(df: float) -> float:
    if _sp_stats is not None and df >= 1.0:
        return float(_sp_stats.t.ppf(0.975, df))
    if df <= 1:
        return 12.7062
    if df <= 2:
        return 4.3027
    if df <= 5:
        return 2.5706
    z = 1.95996398454
    return z + (z**3 + z) / (4.0 * df) + (5 * z**5 + 16 * z**3 + 3 * z) / (96.0 * df * df)


def mean_sd(xs: list[float]) -> tuple[float, float]:
    n = len(xs)
    if n == 0:
        return float("nan"), float("nan")
    mu = sum(xs) / n
    if n < 2:
        return mu, 0.0
    var = sum((x - mu) ** 2 for x in xs) / (n - 1)
    return mu, math.sqrt(max(0.0, var))


def average_ranks(xs: list[float]) -> tuple[list[float], float]:
    idx = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    tie_corr = 0.0
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[idx[j + 1]] == xs[idx[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[idx[k]] = avg
        t = j - i + 1
        if t > 1:
            tie_corr += t**3 - t
        i = j + 1
    return ranks, tie_corr


def _mat_inv(m: list[list[float]]) -> list[list[float]] | None:
    n = len(m)
    aug = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(m)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-12:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        dv = aug[col][col]
        aug[col] = [v / dv for v in aug[col]]
        for r in range(n):
            if r != col:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


# ---- Multiplicity corrections ----

def adjust_multiplicity(pvals: list[float | None]) -> tuple[list[float | None], list[float | None]]:
    valid = [(i, p) for i, p in enumerate(pvals) if p is not None and not math.isnan(p)]
    m = len(valid)
    holm: list[float | None] = [None] * len(pvals)
    bh: list[float | None] = [None] * len(pvals)
    if m == 0:
        return holm, bh
    order = sorted(valid, key=lambda pair: pair[1])
    running_h = 0.0
    for rank, (orig_i, p) in enumerate(order):
        val = min(1.0, p * (m - rank))
        running_h = max(running_h, val)
        holm[orig_i] = running_h
    running_b = 1.0
    for rank in range(m - 1, -1, -1):
        orig_i, p = order[rank]
        val = min(1.0, p * m / (rank + 1))
        running_b = min(running_b, val)
        bh[orig_i] = running_b
    return holm, bh


# ---- Assumption checks ----

def check_normality(xs: list[float]) -> dict[str, Any]:
    n = len(xs)
    if n < 3:
        return {"test": "not_estimable", "stat": None, "p_value": None, "p_formatted": "not_estimable", "normal": None, "n": n}
    mu, sd = mean_sd(xs)
    if sd == 0.0:
        return {"test": "degenerate_zero_var", "stat": 0.0, "p_value": None, "p_formatted": "not_estimable", "normal": False, "n": n}
    if _sp_stats is not None and 3 <= n <= 5000:
        w, p = _sp_stats.shapiro(xs)
        pv = float(p)
        return {"test": "Shapiro-Wilk", "stat": rnum(float(w)), "p_value": pv, "p_formatted": fmt_p(pv), "normal": pv >= 0.05, "n": n}
    m3 = sum(((x - mu) / sd) ** 3 for x in xs) / n
    m4 = sum(((x - mu) / sd) ** 4 for x in xs) / n
    jb = (n / 6.0) * (m3**2 + 0.25 * (m4 - 3.0) ** 2)
    pv = chi2_sf(jb, 2.0)
    return {"test": "Jarque-Bera", "stat": rnum(jb), "p_value": pv, "p_formatted": fmt_p(pv), "normal": pv >= 0.05, "n": n}


def check_levene_bf(groups: list[list[float]]) -> dict[str, Any]:
    valid = [g for g in groups if len(g) >= 2]
    if len(valid) < 2:
        return {"test": "Brown-Forsythe Levene", "f_stat": None, "df1": None, "df2": None, "p_value": None, "p_formatted": "not_estimable", "equal_var": None}
    zs = []
    for g in valid:
        med = quantile(sorted(g), 0.5)
        zs.append([abs(x - med) for x in g])
    all_z = [v for g in zs for v in g]
    grand = sum(all_z) / len(all_z)
    k, n_tot = len(zs), len(all_z)
    ssb = sum(len(g) * ((sum(g) / len(g)) - grand) ** 2 for g in zs)
    ssw = sum(sum((v - (sum(g) / len(g))) ** 2 for v in g) for g in zs)
    df1, df2 = k - 1, n_tot - k
    if df2 <= 0 or ssw <= 0.0:
        return {"test": "Brown-Forsythe Levene", "f_stat": None, "df1": df1, "df2": df2, "p_value": None, "p_formatted": "not_estimable", "equal_var": True if ssw == 0 else None}
    f_val = (ssb / df1) / (ssw / df2)
    pv = f_sf(f_val, df1, df2)
    return {"test": "Brown-Forsythe Levene", "f_stat": rnum(f_val), "df1": df1, "df2": df2, "p_value": pv, "p_formatted": fmt_p(pv), "equal_var": pv >= 0.05}


def check_independence(resids: list[float]) -> dict[str, Any]:
    n = len(resids)
    if n < 6:
        return {"test": "Durbin-Watson", "dw_stat": None, "lag1_autocorr": None, "independent_note": "n < 6"}
    denom = sum(r * r for r in resids)
    if denom <= 0.0:
        return {"test": "Durbin-Watson", "dw_stat": 2.0, "lag1_autocorr": 0.0, "independent_note": "zero variance"}
    dw = sum((resids[i] - resids[i - 1]) ** 2 for i in range(1, n)) / denom
    ac1 = sum(resids[i] * resids[i - 1] for i in range(1, n)) / denom
    return {"test": "Durbin-Watson", "dw_stat": rnum(dw), "lag1_autocorr": rnum(ac1), "independent_note": "ok" if 1.5 <= dw <= 2.5 else "autocorrelation_caution"}


# ---- Core inferential routines ----

def two_group_compare(g1: list[float], g2: list[float], equal_var: bool, use_nonparam: bool, rng: random.Random) -> dict[str, Any]:
    n1, n2 = len(g1), len(g2)
    if n1 < 2 or n2 < 2:
        return {"status": "not_estimable", "method": "two_group_underpowered"}
    m1, s1 = mean_sd(g1)
    m2, s2 = mean_sd(g2)
    if s1 == 0.0 and s2 == 0.0 and m1 == m2:
        return {"status": "not_estimable", "method": "degenerate_zero_variance"}

    if use_nonparam:
        combined = g1 + g2
        ranks, tie = average_ranks(combined)
        r1 = sum(ranks[:n1])
        u1 = r1 - n1 * (n1 + 1) / 2.0
        n_tot = n1 + n2
        mu_u = n1 * n2 / 2.0
        var_u = n1 * n2 * ((n_tot + 1) - tie / max(1.0, n_tot * (n_tot - 1))) / 12.0
        if var_u <= 0:
            return {"status": "not_estimable", "method": "Mann-Whitney U"}
        z = (u1 - mu_u) / math.sqrt(var_u)
        pv = norm_sf2(z)
        rb = (2.0 * u1 / (n1 * n2)) - 1.0
        # Bootstrap 95% CI on rank-biserial r
        boots = []
        for _ in range(250):
            b1 = [g1[rng.randrange(n1)] for _ in range(n1)]
            b2 = [g2[rng.randrange(n2)] for _ in range(n2)]
            rk, _ = average_ranks(b1 + b2)
            ub = sum(rk[:n1]) - n1 * (n1 + 1) / 2.0
            boots.append((2.0 * ub / (n1 * n2)) - 1.0)
        boots.sort()
        ci_lo, ci_hi = rnum(quantile(boots, 0.025)), rnum(quantile(boots, 0.975))
        res_mw: dict[str, Any] = {
            "status": "ok",
            "method": "Mann-Whitney U",
            "statistic_name": "U",
            "statistic": rnum(u1, 3),
            "df": f"n1={n1},n2={n2}",
            "p_value": pv,
            "effect_name": "rank_biserial_r",
            "effect_value": rnum(rb),
            "ci95": [ci_lo, ci_hi],
            "ci_target": "rank_biserial_r_population_parameter",
        }
        if ci_lo is not None and ci_hi is not None and abs(ci_lo) >= 0.9999 and abs(ci_hi) >= 0.9999 and ci_lo == ci_hi:
            res_mw["ci_plausibility_flag"] = "degenerate_boundary_complete_separation_or_small_n"
            res_mw["ci_note"] = "Bootstrap 95% CI collapsed to +/-1 due to complete rank separation or small sample size; interpret uncertainty cautiously."
        if abs(rb) >= 0.999:
            res_mw["manual_review_flag"] = True
            res_mw["extremity_note"] = "Extreme rank-biserial |r|>=0.999 indicates complete separation or small n; manual review recommended."
        return res_mw

    diff = m1 - m2
    if equal_var:
        sp2 = ((n1 - 1) * s1 * s1 + (n2 - 1) * s2 * s2) / max(1, n1 + n2 - 2)
        se = math.sqrt(max(1e-18, sp2 * (1.0 / n1 + 1.0 / n2)))
        df = float(n1 + n2 - 2)
        method = "Student t"
    else:
        v1, v2 = (s1 * s1) / n1, (s2 * s2) / n2
        se = math.sqrt(max(1e-18, v1 + v2))
        den = (v1 * v1) / max(1, n1 - 1) + (v2 * v2) / max(1, n2 - 1)
        df = ((v1 + v2) ** 2) / den if den > 0 else float(n1 + n2 - 2)
        method = "Welch t"
    t_val = diff / se
    pv = t_sf_two_sided(t_val, df)
    sp = math.sqrt(max(1e-18, ((n1 - 1) * s1 * s1 + (n2 - 1) * s2 * s2) / max(1, n1 + n2 - 2)))
    j_corr = 1.0 - 3.0 / max(1.0, 4.0 * (n1 + n2 - 2) - 1.0)
    hedges_g = (diff / sp) * j_corr
    tc = t_crit_95(df)
    se_g = math.sqrt((n1 + n2) / max(1.0, float(n1 * n2)) + (hedges_g * hedges_g) / max(1.0, 2.0 * (n1 + n2 - 2)))
    g_lo = hedges_g - tc * se_g
    g_hi = hedges_g + tc * se_g
    res_p: dict[str, Any] = {
        "status": "ok",
        "method": method,
        "statistic_name": "t",
        "statistic": rnum(t_val),
        "df": rnum(df, 2),
        "p_value": pv,
        "effect_name": "hedges_g",
        "effect_value": rnum(hedges_g),
        "ci95": [rnum(g_lo), rnum(g_hi)],
        "ci_target": "hedges_g_standardized_effect",
        "mean_diff": rnum(diff),
        "mean_diff_ci95": [rnum(diff - tc * se), rnum(diff + tc * se)],
    }
    if abs(hedges_g) >= 5.0:
        res_p["manual_review_flag"] = True
        res_p["extremity_note"] = "Extreme |Hedges' g|>=5.0 indicates small n or complete separation; manual review recommended."
    return res_p


def k_group_compare(groups: list[list[float]], equal_var: bool, use_nonparam: bool) -> dict[str, Any]:
    valid = [g for g in groups if len(g) >= 2]
    k = len(valid)
    n_tot = sum(len(g) for g in valid)
    if k < 3 or n_tot <= k:
        return {"status": "not_estimable", "method": "k_group_underpowered"}

    if use_nonparam:
        flat = [v for g in valid for v in g]
        ranks, tie = average_ranks(flat)
        pos = 0
        h_sum = 0.0
        for g in valid:
            ng = len(g)
            rg = sum(ranks[pos : pos + ng])
            pos += ng
            h_sum += (rg * rg) / ng
        h_raw = (12.0 / (n_tot * (n_tot + 1.0))) * h_sum - 3.0 * (n_tot + 1.0)
        denom = 1.0 - tie / max(1.0, n_tot**3 - n_tot)
        h_val = h_raw / denom if denom > 0 else h_raw
        df = k - 1
        pv = chi2_sf(h_val, df)
        eps2 = max(0.0, min(1.0, (h_val - k + 1.0) / max(1.0, n_tot - k)))
        lo = max(0.0, eps2 - 1.96 * math.sqrt(max(0.0, eps2 * (1 - eps2) / max(1, n_tot - 2))))
        hi = min(1.0, eps2 + 1.96 * math.sqrt(max(0.0, eps2 * (1 - eps2) / max(1, n_tot - 2))))
        return {
            "status": "ok",
            "method": "Kruskal-Wallis H",
            "statistic_name": "H",
            "statistic": rnum(h_val),
            "df": df,
            "p_value": pv,
            "effect_name": "epsilon_squared",
            "effect_value": rnum(eps2),
            "ci95": [rnum(lo), rnum(hi)],
            "ci_target": "epsilon_squared_variance_share",
        }

    means = [mean_sd(g)[0] for g in valid]
    vars_ = [mean_sd(g)[1] ** 2 for g in valid]
    ns = [len(g) for g in valid]
    if not equal_var and all(v > 0 for v in vars_):
        ws = [ni / vi for ni, vi in zip(ns, vars_)]
        wsum = sum(ws)
        xbar_w = sum(wi * mi for wi, mi in zip(ws, means)) / wsum
        num = sum(wi * (mi - xbar_w) ** 2 for wi, mi in zip(ws, means)) / (k - 1)
        lam = sum(((1.0 - wi / wsum) ** 2) / max(1, ni - 1) for wi, ni in zip(ws, ns))
        f_val = num / (1.0 + 2.0 * (k - 2) * lam / max(1.0, k * k - 1.0))
        df1, df2 = float(k - 1), (k * k - 1.0) / max(1e-12, 3.0 * lam)
        pv = f_sf(f_val, df1, df2)
        method = "Welch ANOVA (unequal-variance robust)"
    else:
        all_v = [x for g in valid for x in g]
        grand = sum(all_v) / n_tot
        ssb = sum(ni * (mi - grand) ** 2 for ni, mi in zip(ns, means))
        ssw = sum(sum((x - mi) ** 2 for x in g) for g, mi in zip(valid, means))
        df1, df2 = float(k - 1), float(n_tot - k)
        if ssw <= 0.0:
            return {"status": "not_estimable", "method": "One-way ANOVA degenerate"}
        f_val = (ssb / df1) / (ssw / df2)
        pv = f_sf(f_val, df1, df2)
        method = "One-way ANOVA (equal-variance)"

    all_v = [x for g in valid for x in g]
    grand = sum(all_v) / n_tot
    ssb = sum(len(g) * (mean_sd(g)[0] - grand) ** 2 for g in valid)
    ssw = sum(sum((x - mean_sd(g)[0]) ** 2 for x in g) for g in valid)
    sst = max(1e-18, ssb + ssw)
    msw = ssw / max(1.0, n_tot - k)
    eta2 = ssb / sst
    omega2 = max(0.0, min(1.0, (ssb - (k - 1) * msw) / max(1e-18, sst + msw)))
    lo = max(0.0, eta2 - 1.96 * math.sqrt(max(0.0, eta2 * (1 - eta2) / max(1, n_tot - 2))))
    hi = min(1.0, eta2 + 1.96 * math.sqrt(max(0.0, eta2 * (1 - eta2) / max(1, n_tot - 2))))
    return {
        "status": "ok",
        "method": method,
        "statistic_name": "F",
        "statistic": rnum(f_val),
        "df": f"{round(df1, 1)},{round(df2, 1)}",
        "p_value": pv,
        "effect_name": "eta_squared",
        "effect_value": rnum(eta2),
        "omega_squared": rnum(omega2),
        "ci95": [rnum(lo), rnum(hi)],
        "ci_target": "eta_squared_variance_share",
    }


def _pairwise_post_hoc(
    glabels: list[str],
    gmap: dict[str, list[float]],
    use_nonparam: bool,
    rng: random.Random,
) -> list[dict[str, Any]]:
    active = [k for k in glabels if len(gmap.get(k, [])) >= 2]
    if len(active) < 3:
        return []
    pairs: list[dict[str, Any]] = []
    raw_ps: list[float | None] = []
    for i in range(len(active)):
        for j in range(i + 1, len(active)):
            a_lbl, b_lbl = active[i], active[j]
            ga, gb = gmap[a_lbl], gmap[b_lbl]
            res = two_group_compare(ga, gb, False, use_nonparam, rng)
            if res.get("status") != "ok":
                continue
            pv = res.get("p_value")
            raw_ps.append(pv)
            p_item: dict[str, Any] = {
                "contrast": f"{a_lbl} vs {b_lbl}",
                "n_a": len(ga),
                "n_b": len(gb),
                "method": res.get("method"),
                "statistic_name": res.get("statistic_name"),
                "statistic": res.get("statistic"),
                "df": res.get("df"),
                "p_value": pv,
                "p_formatted": fmt_p(pv),
                "effect_name": res.get("effect_name"),
                "effect_value": res.get("effect_value"),
                "ci95": res.get("ci95"),
            }
            if res.get("ci_plausibility_flag"):
                p_item["ci_plausibility_flag"] = res["ci_plausibility_flag"]
                p_item["ci_note"] = res["ci_note"]
            if res.get("manual_review_flag"):
                p_item["manual_review_flag"] = True
                p_item["extremity_note"] = res["extremity_note"]
            if res.get("mean_diff") is not None:
                p_item["mean_diff"] = res["mean_diff"]
                p_item["mean_diff_ci95"] = res.get("mean_diff_ci95")
            else:
                ma, sa = mean_sd(ga)
                mb, sb = mean_sd(gb)
                na, nb = len(ga), len(gb)
                va, vb = (sa * sa) / max(1, na), (sb * sb) / max(1, nb)
                se_d = math.sqrt(max(1e-18, va + vb))
                den = (va * va) / max(1, na - 1) + (vb * vb) / max(1, nb - 1)
                df_d = ((va + vb) ** 2) / den if den > 0 else float(max(1, na + nb - 2))
                tc_d = t_crit_95(df_d)
                diff_ab = ma - mb
                p_item["mean_diff"] = rnum(diff_ab)
                p_item["mean_diff_ci95"] = [rnum(diff_ab - tc_d * se_d), rnum(diff_ab + tc_d * se_d)]
            pairs.append(p_item)
    if pairs:
        h_adj, b_adj = adjust_multiplicity(raw_ps)
        for p_rec, ph, qb in zip(pairs, h_adj, b_adj):
            p_rec["p_holm"] = rpval(ph)
            p_rec["q_bh"] = rpval(qb)
            p_rec["p_holm_formatted"] = fmt_p(ph)
            p_rec["q_bh_formatted"] = fmt_p(qb)
    return pairs


def correlation_pair(xs: list[float], ys: list[float], method: str = "pearson") -> dict[str, Any] | None:
    n = len(xs)
    if n < 4:
        return None
    ax, ay = (average_ranks(xs)[0], average_ranks(ys)[0]) if method == "spearman" else (xs, ys)
    mx, sx = mean_sd(ax)
    my, sy = mean_sd(ay)
    if sx == 0.0 or sy == 0.0:
        return None
    r = sum((a - mx) * (b - my) for a, b in zip(ax, ay)) / ((n - 1) * sx * sy)
    r = max(-0.999999, min(0.999999, r))
    t_val = r * math.sqrt((n - 2) / max(1e-12, 1.0 - r * r))
    pv = t_sf_two_sided(t_val, n - 2)
    z = 0.5 * math.log((1.0 + r) / (1.0 - r))
    se_z = 1.0 / math.sqrt(max(1.0, n - 3))
    lo = math.tanh(z - 1.95996 * se_z)
    hi = math.tanh(z + 1.95996 * se_z)
    return {
        "method": method,
        "n": n,
        "estimate": rnum(r),
        "t_stat": rnum(t_val),
        "df": n - 2,
        "p_value": pv,
        "p_formatted": fmt_p(pv),
        "ci95": [rnum(lo), rnum(hi)],
    }


def fit_ols(y: list[float], xcols: dict[str, list[float]]) -> dict[str, Any] | None:
    names = list(xcols.keys())
    n = len(y)
    p = len(names)
    if n <= p + 3 or p == 0:
        return None
    x_mat = [[1.0] + [xcols[c][i] for c in names] for i in range(n)]
    k = p + 1
    xtx = [[sum(x_mat[i][a] * x_mat[i][b] for i in range(n)) for b in range(k)] for a in range(k)]
    xtx_inv = _mat_inv(xtx)
    if xtx_inv is None:
        return None
    xty = [sum(x_mat[i][a] * y[i] for i in range(n)) for a in range(k)]
    beta = [sum(xtx_inv[a][b] * xty[b] for b in range(k)) for a in range(k)]
    preds = [sum(x_mat[i][a] * beta[a] for a in range(k)) for i in range(n)]
    resids = [y[i] - preds[i] for i in range(n)]
    ybar = sum(y) / n
    sst = sum((yi - ybar) ** 2 for yi in y)
    sse = sum(e * e for e in resids)
    r2 = 1.0 - sse / max(1e-18, sst)
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(1, n - k)
    df_res = n - k
    # HC3 robust variance
    meat = [[0.0] * k for _ in range(k)]
    for i in range(n):
        xi = x_mat[i]
        h_ii = sum(xi[a] * sum(xtx_inv[a][b] * xi[b] for b in range(k)) for a in range(k))
        scale = (resids[i] / max(0.05, 1.0 - h_ii)) ** 2
        for a in range(k):
            for b in range(k):
                meat[a][b] += scale * xi[a] * xi[b]
    tmp = [[sum(xtx_inv[a][c] * meat[c][b] for c in range(k)) for b in range(k)] for a in range(k)]
    vcov_hc3 = [[sum(tmp[a][c] * xtx_inv[c][b] for c in range(k)) for b in range(k)] for a in range(k)]
    tc = t_crit_95(df_res)
    coefs = []
    for idx, label in enumerate(["(intercept)"] + names):
        se = math.sqrt(max(1e-18, vcov_hc3[idx][idx]))
        t_v = beta[idx] / se
        pv = t_sf_two_sided(t_v, df_res)
        coefs.append(
            {
                "term": label,
                "beta": rnum(beta[idx]),
                "hc3_se": rnum(se),
                "t_stat": rnum(t_v),
                "df": df_res,
                "p_value": pv,
                "p_formatted": fmt_p(pv),
                "ci95": [rnum(beta[idx] - tc * se), rnum(beta[idx] + tc * se)],
            }
        )
    # VIF per predictor
    vifs: dict[str, float | None] = {}
    for j, name in enumerate(names):
        others = {nm: xcols[nm] for nm in names if nm != name}
        if not others:
            vifs[name] = 1.0
        else:
            sub = fit_ols(xcols[name], others)
            if sub and sub["r2"] is not None and sub["r2"] < 0.9999:
                vifs[name] = rnum(1.0 / (1.0 - sub["r2"]), 2)
            else:
                vifs[name] = None
    return {
        "n": n,
        "df_residual": df_res,
        "r2": rnum(r2),
        "adj_r2": rnum(adj_r2),
        "residual_normality": check_normality(resids),
        "independence": check_independence(resids),
        "vif": vifs,
        "coefficients": coefs,
    }


# ---- Plotting (matplotlib + pure-Python SVG/PNG fallback) ----

def _write_fallback_png(path: Path, width: int = 320, height: int = 180) -> None:
    def chunk(ctype: bytes, data: bytes) -> bytes:
        c = ctype + data
        return struct.pack(">I", len(data)) + c + struct.pack(">I", zlib.crc32(c) & 0xFFFFFFFF)

    rows = bytearray()
    for y in range(height):
        rows.append(0)
        for x in range(width):
            if y in (20, height - 25) and 30 <= x <= width - 20:
                rows.extend((40, 40, 40))
            elif x in (30, width - 20) and 20 <= y <= height - 25:
                rows.extend((40, 40, 40))
            else:
                rows.extend((255, 255, 255))
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    png = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(bytes(rows))) + chunk(b"IEND", b"")
    path.write_bytes(png)


def _write_svg_chart(path: Path, title: str, group_labels: list[str], medians: list[float], unit: str) -> None:
    w, h = 680, 320
    pad_l, pad_r, pad_t, pad_b = 70, 30, 50, 60
    max_v = max([abs(m) for m in medians] + [1.0])
    plot_w, plot_h = w - pad_l - pad_r, h - pad_t - pad_b
    bars = []
    n = max(1, len(group_labels))
    slot = plot_w / n
    for i, (lbl, val) in enumerate(zip(group_labels, medians)):
        bh = max(6.0, (abs(val) / max_v) * (plot_h * 0.85))
        bx = pad_l + i * slot + slot * 0.2
        bw = slot * 0.6
        by = pad_t + plot_h - bh
        col = PALETTE[i % len(PALETTE)]
        bars.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" opacity="0.88" />')
        bars.append(f'<text x="{bx + bw/2:.1f}" y="{by - 6:.1f}" text-anchor="middle" font-size="11" fill="#111">{val:.3g}</text>')
        bars.append(f'<text x="{bx + bw/2:.1f}" y="{h - 28}" text-anchor="middle" font-size="11" fill="#222">{lbl[:16]}</text>')
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">'
        f'<rect width="100%" height="100%" fill="#FFFFFF"/>'
        f'<text x="{w/2:.1f}" y="26" text-anchor="middle" font-size="14" font-weight="bold" fill="#111">{title[:58]}</text>'
        f'<line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{pad_t+plot_h}" stroke="#333" stroke-width="1.2"/>'
        f'<line x1="{pad_l}" y1="{pad_t+plot_h}" x2="{w-pad_r}" y2="{pad_t+plot_h}" stroke="#333" stroke-width="1.2"/>'
        f'<text x="18" y="{pad_t + plot_h/2:.1f}" text-anchor="middle" font-size="11" fill="#333" transform="rotate(-90 18 {pad_t + plot_h/2:.1f})">Median ({unit})</text>'
        + "".join(bars)
        + "</svg>"
    )
    path.write_text(svg, encoding="utf-8")


def render_diagnostic_figures(
    png_path: Path,
    svg_path: Path,
    title: str,
    group_map: dict[str, list[float]],
    y_label: str,
    unit: str,
) -> dict[str, Any]:
    png_path.parent.mkdir(parents=True, exist_ok=True)
    svg_path.parent.mkdir(parents=True, exist_ok=True)
    labels = list(group_map.keys())[:8]
    data = [group_map[k] for k in labels if group_map[k]]
    labels = [k for k in labels if group_map[k]]
    medians = [quantile(sorted(g), 0.5) for g in data] if data else [0.0]

    # Always write editable SVG with <text> elements
    _write_svg_chart(svg_path, title, labels or ["all"], medians, unit)

    if _plt is not None and data:
        try:
            _plt.rcParams["svg.fonttype"] = "none"
            fig, (ax1, ax2) = _plt.subplots(1, 2, figsize=(9.2, 4.0), facecolor="white")
            fig.patch.set_facecolor("white")
            bp = ax1.boxplot(data, tick_labels=[s[:14] for s in labels], patch_artist=True)
            for idx, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(PALETTE[idx % len(PALETTE)])
                patch.set_alpha(0.65)
            ax1.set_title(f"{y_label} by group", fontsize=10)
            ax1.set_ylabel(f"{y_label} ({unit})" if unit != "unstated" else y_label, fontsize=9)
            ax1.grid(axis="y", linestyle="--", alpha=0.35)

            all_vals = [x for g in data for x in g]
            ax2.hist(all_vals, bins=min(20, max(6, len(all_vals) // 4)), color=PALETTE[0], alpha=0.78, edgecolor="white")
            ax2.set_title("Overall distribution", fontsize=10)
            ax2.set_xlabel(f"{y_label} ({unit})" if unit != "unstated" else y_label, fontsize=9)
            ax2.set_ylabel("Count", fontsize=9)
            ax2.grid(axis="y", linestyle="--", alpha=0.35)
            fig.suptitle(title[:70], fontsize=11)
            fig.tight_layout()
            fig.savefig(png_path, dpi=300, facecolor="white")
            _plt.close(fig)
            return {"created": True, "backend": "matplotlib", "png_file": png_path.name, "svg_file": svg_path.name, "editable_svg_text": True}
        except Exception:
            pass

    _write_fallback_png(png_path)
    return {"created": True, "backend": "stdlib_fallback", "png_file": png_path.name, "svg_file": svg_path.name, "editable_svg_text": True}


# ---- Full pipeline ----

def _pick_group_col(df: DatasetFrame, spec: dict[str, Any]) -> str | None:
    req = spec.get("group_column")
    if isinstance(req, str) and req in df.columns:
        return req
    for c in df.columns:
        ca = df.column_audits.get(c)
        if ca and ca.inferred_kind == "categorical" and c not in df.key_columns:
            uniq = {str(r.get(c)).strip() for r in df.rows if r.get(c) is not None and str(r.get(c)).strip() != ""}
            if 2 <= len(uniq) <= 8:
                return c
    return None


def _pick_numeric_cols(df: DatasetFrame, spec: dict[str, Any]) -> list[str]:
    nums = [c for c in df.columns if df.column_audits.get(c) and df.column_audits[c].inferred_kind == "numeric" and c not in df.key_columns]
    req_targets = spec.get("target_columns") or []
    y_col = spec.get("y_column")
    ordered: list[str] = []
    if isinstance(y_col, str) and y_col in nums:
        ordered.append(y_col)
    for t in req_targets:
        if isinstance(t, str) and t in nums and t not in ordered:
            ordered.append(t)
    for c in nums:
        if c not in ordered:
            ordered.append(c)
    return ordered[:6]


def run_analysis(bundle: IngestBundle, png_path: Path, svg_path: Path, seed: int = RNG_SEED) -> dict[str, Any]:
    rng = random.Random(seed)
    primary_df = max(bundle.frames, key=lambda f: len(f.rows)) if bundle.frames else None

    descriptive: list[dict[str, Any]] = []
    assumptions: list[dict[str, Any]] = []
    tests: list[dict[str, Any]] = []
    effects: list[dict[str, Any]] = []
    ci_map: dict[str, Any] = {}
    corrs: list[dict[str, Any]] = []
    regressions: list[dict[str, Any]] = []
    viz_audit: dict[str, Any] = {"created": False, "selection_rationale": "No numeric dataset available."}

    if primary_df is not None:
        gcol = _pick_group_col(primary_df, bundle.case_spec)
        ncols = _pick_numeric_cols(primary_df, bundle.case_spec)
        dup_set = set(primary_df.duplicate_row_indices)

        for idx, col in enumerate(ncols):
            ca = primary_df.column_audits[col]
            role = "primary" if idx == 0 else "secondary"
            raw_vals = [v for r in primary_df.rows if (v := parse_float(r.get(col))) is not None]
            if not raw_vals:
                continue
            svals = sorted(raw_vals)
            mu, sd = mean_sd(raw_vals)
            se_mu = sd / math.sqrt(max(1, len(raw_vals))) if len(raw_vals) >= 2 else 0.0
            tc_mu = t_crit_95(max(1.0, float(len(raw_vals) - 1))) if len(raw_vals) >= 2 else 0.0
            mean_ci95 = [rnum(mu - tc_mu * se_mu), rnum(mu + tc_mu * se_mu)] if len(raw_vals) >= 2 else [None, None]
            q1, med, q3 = quantile(svals, 0.25), quantile(svals, 0.5), quantile(svals, 0.75)
            norm = check_normality(raw_vals)
            desc_entry = {
                "column": col,
                "role": role,
                "unit": ca.unit,
                "n_valid": len(raw_vals),
                "n_missing": ca.n_missing,
                "n_lod": ca.n_lod,
                "n_true_zero": ca.n_true_zero,
                "mean": rnum(mu),
                "sd": rnum(sd),
                "mean_ci95": mean_ci95,
                "median": rnum(med),
                "q1": rnum(q1),
                "q3": rnum(q3),
                "iqr": rnum(q3 - q1),
                "normality": norm,
                "preferred_summary": f"Mean±SD={rnum(mu,3)}±{rnum(sd,3)} (95% CI [{mean_ci95[0]}, {mean_ci95[1]}])" if norm.get("normal") else f"Median[IQR]={rnum(med,3)}[{rnum(q1,3)},{rnum(q3,3)}]",
            }
            descriptive.append(desc_entry)

            if gcol:
                gmap: dict[str, list[float]] = defaultdict(list)
                gmap_dedup: dict[str, list[float]] = defaultdict(list)
                gmap_no_out: dict[str, list[float]] = defaultdict(list)
                out_set = set(ca.outlier_iqr_indices)
                for ridx, r in enumerate(primary_df.rows):
                    gk = str(r.get(gcol) or "").strip()
                    fv = parse_float(r.get(col))
                    if gk and fv is not None:
                        gmap[gk].append(fv)
                        if ridx not in dup_set:
                            gmap_dedup[gk].append(fv)
                        if ridx not in out_set:
                            gmap_no_out[gk].append(fv)
                glabels = sorted(gmap.keys())
                glists = [gmap[k] for k in glabels if len(gmap[k]) >= 2]
                if len(glists) >= 2:
                    gnorms = {k: check_normality(gmap[k]) for k in glabels if len(gmap[k]) >= 3}
                    lev = check_levene_bf(glists)
                    all_norm = bool(gnorms) and all(bool(v.get("normal")) for v in gnorms.values())
                    eq_var = bool(lev.get("equal_var"))
                    use_np = not all_norm
                    assumptions.append(
                        {
                            "column": col,
                            "group_column": gcol,
                            "groups_n": {k: len(gmap[k]) for k in glabels},
                            "group_normality": {k: {"test": v["test"], "p_formatted": v["p_formatted"], "normal": v["normal"]} for k, v in gnorms.items()},
                            "homoscedasticity": lev,
                            "route": "nonparametric" if use_np else ("parametric_equal_var" if eq_var else "parametric_welch"),
                        }
                    )
                    if len(glists) == 2:
                        main_res = two_group_compare(glists[0], glists[1], eq_var, use_np, rng)
                        alt_res = two_group_compare(glists[0], glists[1], False, not use_np, rng)
                        dedup_res = two_group_compare([gmap_dedup[k] for k in glabels if len(gmap_dedup[k]) >= 2][0], [gmap_dedup[k] for k in glabels if len(gmap_dedup[k]) >= 2][1], eq_var, use_np, rng) if len([gmap_dedup[k] for k in glabels if len(gmap_dedup[k]) >= 2]) == 2 else None
                        noout_res = two_group_compare([gmap_no_out[k] for k in glabels if len(gmap_no_out[k]) >= 2][0], [gmap_no_out[k] for k in glabels if len(gmap_no_out[k]) >= 2][1], eq_var, use_np, rng) if len([gmap_no_out[k] for k in glabels if len(gmap_no_out[k]) >= 2]) == 2 else None
                    else:
                        main_res = k_group_compare(glists, eq_var, use_np)
                        alt_res = k_group_compare(glists, False, not use_np)
                        dd = [gmap_dedup[k] for k in glabels if len(gmap_dedup[k]) >= 2]
                        oo = [gmap_no_out[k] for k in glabels if len(gmap_no_out[k]) >= 2]
                        dedup_res = k_group_compare(dd, eq_var, use_np) if len(dd) >= 3 else None
                        noout_res = k_group_compare(oo, eq_var, use_np) if len(oo) >= 3 else None

                    post_hoc: list[dict[str, Any]] = []
                    if len(glists) >= 3 and main_res.get("status") == "ok":
                        pv_omni = main_res.get("p_value")
                        if pv_omni is not None and float(pv_omni) < 0.05:
                            post_hoc = _pairwise_post_hoc(glabels, gmap, use_np, rng)

                    tid = f"T_{len(tests) + 1:02d}"
                    rec = {
                        "test_id": tid,
                        "column": col,
                        "group_column": gcol,
                        "role": role,
                        "status": main_res.get("status", "not_estimable"),
                        "method": main_res.get("method"),
                        "statistic_name": main_res.get("statistic_name"),
                        "statistic": main_res.get("statistic"),
                        "df": main_res.get("df"),
                        "p_value": main_res.get("p_value"),
                        "p_formatted": fmt_p(main_res.get("p_value")),
                        "effect_name": main_res.get("effect_name"),
                        "effect_value": main_res.get("effect_value"),
                        "ci95": main_res.get("ci95"),
                        "groups_n": {k: len(gmap[k]) for k in glabels},
                        "sensitivity": {
                            "alt_method": alt_res.get("method"),
                            "alt_p_formatted": fmt_p(alt_res.get("p_value")),
                            "dedup_p_formatted": fmt_p(dedup_res.get("p_value")) if dedup_res else "not_applicable",
                            "no_outlier_p_formatted": fmt_p(noout_res.get("p_value")) if noout_res else "not_applicable",
                        },
                    }
                    if main_res.get("omega_squared") is not None:
                        rec["omega_squared"] = main_res.get("omega_squared")
                    if main_res.get("ci_plausibility_flag"):
                        rec["ci_plausibility_flag"] = main_res["ci_plausibility_flag"]
                        rec["ci_note"] = main_res["ci_note"]
                    if main_res.get("manual_review_flag"):
                        rec["manual_review_flag"] = True
                        rec["extremity_note"] = main_res["extremity_note"]
                    if post_hoc:
                        rec["post_hoc_pairwise"] = post_hoc
                    tests.append(rec)
                    if main_res.get("effect_name"):
                        effects.append(
                            {
                                "test_id": tid,
                                "column": col,
                                "name": main_res["effect_name"],
                                "estimate": main_res["effect_value"],
                                "ci95": main_res["ci95"],
                                "ci_meaning": "population_parameter_precision_not_individual_range",
                            }
                        )
                        ci_map[tid] = {"ci95": main_res["ci95"], "target": main_res.get("ci_target")}
                        for ph in post_hoc:
                            ci_map[f"{tid}:{ph['contrast']}"] = {
                                "ci95": ph.get("ci95"),
                                "mean_diff": ph.get("mean_diff"),
                                "mean_diff_ci95": ph.get("mean_diff_ci95"),
                            }

        # Multiplicity correction across omnibus tests
        h_adj, b_adj = adjust_multiplicity([t.get("p_value") for t in tests])
        for t, ph, qb in zip(tests, h_adj, b_adj):
            t["p_holm"] = rpval(ph)
            t["q_bh"] = rpval(qb)
            t["p_holm_formatted"] = fmt_p(ph)
            t["q_bh_formatted"] = fmt_p(qb)

        # Pairwise correlations
        for i in range(len(ncols)):
            for j in range(i + 1, len(ncols)):
                c1, c2 = ncols[i], ncols[j]
                pairs = [(a, b) for r in primary_df.rows if (a := parse_float(r.get(c1))) is not None and (b := parse_float(r.get(c2))) is not None]
                if len(pairs) >= 5:
                    xs, ys = [p[0] for p in pairs], [p[1] for p in pairs]
                    pr = correlation_pair(xs, ys, "pearson")
                    sr = correlation_pair(xs, ys, "spearman")
                    if pr:
                        pr["pair"] = f"{c1}~{c2}"
                        corrs.append(pr)
                    if sr:
                        sr["pair"] = f"{c1}~{c2}"
                        corrs.append(sr)
        if corrs:
            ch, cb = adjust_multiplicity([c.get("p_value") for c in corrs])
            for c, ph, qb in zip(corrs, ch, cb):
                c["q_bh"] = rpval(qb)
                c["p_holm"] = rpval(ph)

        # OLS Regression
        y_col = str(bundle.case_spec.get("y_column") or (ncols[0] if ncols else ""))
        pred_candidates = [c for c in (bundle.case_spec.get("predictors") or ncols[1:]) if c in primary_df.columns and c != y_col][:5]
        if y_col and pred_candidates:
            y_vals: list[float] = []
            x_dict: dict[str, list[float]] = {c: [] for c in pred_candidates}
            y_out_set = set(primary_df.column_audits[y_col].outlier_iqr_indices) if y_col in primary_df.column_audits else set()
            y_no: list[float] = []
            x_no: dict[str, list[float]] = {c: [] for c in pred_candidates}
            n_out_excl = 0
            for ridx, r in enumerate(primary_df.rows):
                yv = parse_float(r.get(y_col))
                xvs = [parse_float(r.get(c)) for c in pred_candidates]
                if yv is not None and all(v is not None for v in xvs):
                    y_vals.append(yv)
                    for c, xv in zip(pred_candidates, xvs):
                        x_dict[c].append(float(xv))
                    if ridx in y_out_set:
                        n_out_excl += 1
                    else:
                        y_no.append(yv)
                        for c, xv in zip(pred_candidates, xvs):
                            x_no[c].append(float(xv))
            ols = fit_ols(y_vals, x_dict)
            if ols:
                ols["response"] = y_col
                ols["predictors"] = pred_candidates
                ols_no = fit_ols(y_no, x_no) if (n_out_excl > 0 and len(y_no) >= len(pred_candidates) + 3) else ols
                if ols_no and ols.get("r2") is not None and ols_no.get("r2") is not None:
                    ols["sensitivity_no_outlier"] = {
                        "n_excluded": n_out_excl,
                        "r2_full": ols["r2"],
                        "r2_no_outlier": ols_no["r2"],
                        "delta_r2": rnum(float(ols_no["r2"]) - float(ols["r2"])),
                    }
                regressions.append(ols)

        # Diagnostic plot for primary metric
        if ncols:
            pcol = ncols[0]
            gplot: dict[str, list[float]] = defaultdict(list)
            for r in primary_df.rows:
                fv = parse_float(r.get(pcol))
                if fv is not None:
                    gk = str(r.get(gcol) or "all").strip() if gcol else "all"
                    gplot[gk].append(fv)
            viz_audit = render_diagnostic_figures(
                png_path,
                svg_path,
                f"{bundle.title}: {pcol}",
                dict(gplot),
                pcol,
                primary_df.column_audits[pcol].unit,
            )
            viz_audit["selection_rationale"] = "Boxplot + histogram selected to display spread, skew, and outliers on Okabe-Ito palette."

    return {
        "descriptive_stats": descriptive,
        "assumption_checks": assumptions,
        "inferential_tests": tests,
        "effect_sizes": effects,
        "confidence_intervals": ci_map,
        "correlations": corrs,
        "regressions": regressions,
        "visualization_audit": viz_audit,
        "primary_table": primary_df.name if primary_df else None,
        "total_rows": sum(len(f.rows) for f in bundle.frames),
        "seed": seed,
    }
