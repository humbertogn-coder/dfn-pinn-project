"""Series tables used by the robustness checks and the exploration.

model_series()   per-cycle fits of scripts/lispan_spandb_cycles.py (saved in report/cycles/cycles_v5_all.json), with the
                 cycle statuses recomputed for any misfit threshold / reference rule, plus covariates of the cell.
free_series()    MODEL-FREE cycling series from every digitized discharge curve of SPAN-DB (no network, no rate fit):
                 end capacity and mean voltage at normalized capacity for each cycle.
retention()      capacity retention after N cycles as REPORTED in the papers (scalars table).
"""
import json
import math
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

from common import ROOT, num

OUTLIER_Q = 0.67          # same rule as scripts/lispan_spandb_cycles.py
ONE_C_S = 1303.8          # mA per g of model sulfur at 1 C (w_S = 1)


def series_labels(keys):
    """Label of every (cell, test, current, basis) group of curves: 'test@current'.  The mass basis is appended
    ('#basis') only when the same cell, test and current occur with more than one basis, so (cell, label) is always
    unique while the labels of earlier outputs stay unchanged."""
    n = Counter(k[:3] for k in keys)
    return {k: f"{k[1]}@{k[2]}" + (f"#{k[3]}" if n[k[:3]] > 1 else "") for k in keys}


def series_id(cell, test, i, basis):
    """Stable identifier of a series: cell, test, current (rounded to 1e-6 mA/g) and mass basis."""
    return f"{cell}|{test}|{i}|{basis}"


def check_unique(long, cols=("series_id", "cycle")):
    """Every (series, cycle) must occur once in a long table; joins on series_id rely on it."""
    if len(long) and long.duplicated(list(cols)).any():
        dup = long[long.duplicated(list(cols), keep=False)][list(cols)].head()
        raise ValueError(f"duplicate {cols} in the long table:\n{dup}")


def slope_per_100(cyc, y, min_span=20):
    cyc, y = np.asarray(cyc, float), np.asarray(y, float)
    ok = np.isfinite(cyc) & np.isfinite(y)
    if ok.sum() < 2 or np.ptp(cyc[ok]) < min_span:
        return np.nan
    return float(100.0 * np.polyfit(cyc[ok], y[ok], 1)[0])


def at_horizon(cyc, y, ref_cycle, h):
    """y interpolated h cycles after the reference (NaN when the series does not reach it)."""
    cyc, y = np.asarray(cyc, float) - ref_cycle, np.asarray(y, float)
    if len(cyc) < 2 or cyc.max() < h:
        return np.nan
    return float(np.interp(h, cyc, y))


# ------------------------------------------------------------------ model-based series
def model_series(meta, path=None, thr=25.0, min_span=20, ref_min_cycle=2, variant=None):
    """Series table from the saved per-cycle fits.  thr: misfit threshold [mV] for a 'described' cycle; the reference
    is the first described cycle >= ref_min_cycle.  Returns (series DataFrame, long DataFrame of described cycles)."""
    path = path or ROOT / "report" / "cycles" / "cycles_v5_all.json"
    S = json.loads(open(path).read())["series"]
    out, long = [], []
    for s in S:
        rows = [r for r in s["rows"] if r.get("w_S") is not None and r.get("status") not in ("activation", "outlier", "rate_edge", "error")]
        rows = [r for r in rows if r.get("rms_mV") is not None]
        # dV is stored relative to the stored reference; recompute relative quantities from a common origin
        base = [r for r in s["rows"] if r.get("status") == "reference"]
        have_dv = all(r.get("dV_mV") is not None for r in rows) and bool(base)
        ok = [r for r in rows if r["rms_mV"] <= thr and r["cycle"] >= ref_min_cycle]
        m = meta.loc[s["cell"]] if s["cell"] in meta.index else None
        rec = {"cell": s["cell"], "paper": s["paper"], "class": s["class"], "test": s["test_id"],
               "rate_described": bool(s["rate_described"]), "i_mA_g": s["i_sp_mA_g"], "j_mA_cm2": s["current_mA_cm2"],
               "rate_fit_rms_mV": s["rate_fit_rms_mV"], "n_curves": s["n_cycles"], "stored_usable": bool(s["usable"]),
               "stored_series_status": s["series_status"]}
        if m is not None:
            for k in ("year", "salt", "separator", "dopant", "s_frac", "loading_S_mg_cm2", "li_thickness_um", "es_ratio",
                      "temperature_C", "format", "synthesis_T_C", "li_metal", "electrode", "material"):
                rec[k] = m[k]
        usable = have_dv and len(ok) >= 2 and s["series_status"] == "ok"
        rec["usable"] = bool(usable)
        if usable:
            ref = ok[0]
            cyc = [r["cycle"] for r in ok]
            # stored w_rel / dV are relative to the stored reference: re-reference to the new one
            w = [r["w_S"] / ref["w_S"] for r in ok]
            dv = [r["dV_mV"] - ref["dV_mV"] for r in ok]
            q = [r["q_end"] / ref["q_end"] for r in ok]
            rec.update({"ref_cycle": ref["cycle"], "last_cycle": cyc[-1], "span": cyc[-1] - cyc[0], "n_good": len(ok),
                        "w_last": w[-1], "dV_last": dv[-1], "q_last": q[-1], "w_S_ref": ref["w_S"],
                        "median_rms": float(np.median([r["rms_mV"] for r in ok]))})
            rec["w_loss_100"] = -slope_per_100(cyc, w, min_span) * 100.0      # % of the reference active sulfur per 100 cycles
            rec["q_loss_100"] = -slope_per_100(cyc, q, min_span) * 100.0
            rec["dV_100"] = slope_per_100(cyc, dv, min_span)                  # mV per 100 cycles
            for h in (50, 100, 200):
                rec[f"w_loss_at{h}"] = 100.0 * (1.0 - at_horizon(cyc, w, ref["cycle"], h))
                rec[f"dV_at{h}"] = at_horizon(cyc, dv, ref["cycle"], h)
            rec["model_rate_C"] = (s["i_sp_mA_g"] / (ref["w_S"] * ONE_C_S)) if ref["w_S"] else np.nan
            for r, wi, dvi, qi in zip(ok, w, dv, q):
                long.append({"cell": s["cell"], "paper": s["paper"], "class": s["class"], "series": s["test_id"] + f"@{s['i_sp_mA_g']:.4g}",
                             "cycle": r["cycle"], "dn": r["cycle"] - ref["cycle"], "w_rel": wi, "dV": dvi, "q_rel": qi,
                             "rms": r["rms_mV"]})
        out.append(rec)
    return pd.DataFrame(out), pd.DataFrame(long)


# ------------------------------------------------------------------ model-free series
def mean_voltage(q, v, lo=0.10, hi=0.80, n=60):
    """Mean voltage between lo and hi of the curve's own end capacity (NaN when the curve does not cover the window)."""
    q, v = np.asarray(q, float), np.asarray(v, float)
    o = np.argsort(q)
    q, v = q[o], v[o]
    qe = q[-1]
    if qe <= 0 or q[0] > lo * qe:
        return np.nan
    x = np.linspace(lo * qe, hi * qe, n)
    return float(np.mean(np.interp(x, q, v)))


def free_series(K, meta, direction="discharge", min_span=20, types=("cycling",)):
    """Model-free cycling series: one per (cell, test, current, basis) with >= 2 cycles >= 2.
    Reference = first cycle >= 2 (cycle 1 is SPAN's activation).  Per series: capacity loss per 100 cycles (slope of
    q_end / q_ref, in %), change of the mean voltage at normalized capacity per 100 cycles [mV], values at fixed
    horizons, and the first-cycle ratios when cycle 1 exists.  Returns (series DataFrame, long DataFrame)."""
    grp = defaultdict(dict)
    for k in K:
        if k["type"] not in types or k["direction"] != direction or k["cycle"] is None:
            continue
        key = (k["cell"], k["test"], None if k["i"] is None else round(k["i"], 6), k["basis"])
        cur = grp[key].get(k["cycle"])
        if cur is None or (cur["qc"] != "ok" and k["qc"] == "ok"):
            grp[key][k["cycle"]] = k
    out, long = [], []
    labels = series_labels(list(grp))
    for (cell, test, i, basis), d in grp.items():
        label, sid = labels[(cell, test, i, basis)], series_id(cell, test, i, basis)
        cyc = sorted(c for c in d if c >= 2)
        if len(cyc) < 2 or cell not in meta.index:
            continue
        qe = {c: float(np.max(d[c]["q"])) for c in d}
        # outlier rule of the model-based analysis: a curve ending below 0.67 x a later cycle's end capacity
        cyc = [c for c in cyc if not any(qe[c] < OUTLIER_Q * qe[c2] for c2 in cyc if c2 > c)]
        if len(cyc) < 2:
            continue
        ref = cyc[0]
        vm = {c: mean_voltage(d[c]["q"], d[c]["V"]) for c in d}
        q = [qe[c] / qe[ref] for c in cyc]
        dv = [1e3 * (vm[ref] - vm[c]) for c in cyc]                       # mV, positive = voltage lost
        m = meta.loc[cell]
        g_s = d[ref]["g_s_per_g_basis"]
        rec = {"cell": cell, "paper": m["paper"], "class": m["class"], "test": test, "i_mA_g": i, "basis": basis,
               "series": label, "series_id": sid,
               "i_per_gS": (i / g_s) if (i and g_s) else np.nan,
               "q_ref_per_gS": (qe[ref] / g_s) if g_s else np.nan,
               "ref_cycle": ref, "last_cycle": cyc[-1], "span": cyc[-1] - ref, "n_cycles": len(cyc),
               "q_last": q[-1], "q_loss_100": -100.0 * slope_per_100(cyc, q, min_span),
               "dV_100": slope_per_100(cyc, dv, min_span),
               "q_log_loss_100": (-100.0 * math.log(q[-1]) / (cyc[-1] - ref) * 100.0) if (cyc[-1] - ref) >= min_span and q[-1] > 0 else np.nan,
               "flagged": any(d[c]["qc"] != "ok" for c in cyc)}
        for h in (50, 100, 200):
            rec[f"q_loss_at{h}"] = 100.0 * (1.0 - at_horizon(cyc, q, ref, h))
            rec[f"dV_at{h}"] = at_horizon(cyc, dv, ref, h)
        if 1 in d:
            rec["q1_over_qref"] = qe[1] / qe[ref]
            rec["dV1_mV"] = 1e3 * (vm[ref] - vm[1]) if np.isfinite(vm[1]) and np.isfinite(vm[ref]) else np.nan   # > 0: cycle 1 lower
        for k in ("year", "salt", "separator", "dopant", "s_frac", "loading_S_mg_cm2", "li_thickness_um", "es_ratio",
                  "temperature_C", "format", "synthesis_T_C", "li_metal", "electrode", "material"):
            rec[k] = m[k]
        out.append(rec)
        for c, qi, dvi in zip(cyc, q, dv):
            long.append({"cell": cell, "paper": m["paper"], "class": m["class"], "series": label, "series_id": sid,
                         "test": test, "i_mA_g": i, "basis": basis, "cycle": c, "dn": c - ref, "q_rel": qi, "dV": dvi})
    L = pd.DataFrame(long)
    check_unique(L)
    return pd.DataFrame(out), L


# ------------------------------------------------------------------ reported retention
def retention(T, meta):
    """Capacity retention after N cycles as reported in the text/tables of the papers (scalars with an explicit
    'retention' quantity, a % value and a cycle count in the condition)."""
    rows = []
    for r in T["scalars"].to_dict("records"):
        qn = r["quantity"].lower()
        if "retention" not in qn or "energy" in qn:
            continue
        if "%" not in r["unit"]:
            continue
        v = num(r["value"])
        cond = r["condition"].replace(",", " ")
        m = re.search(r"(\d{2,5})\s*(?:th\s*)?(?:cycles|cycle\b)", cond) or re.search(r"(?:after|over|for)\s*(\d{2,5})", cond)
        if v is None or m is None:
            continue
        n = float(m.group(1))
        if not (10 <= n <= 5000) or not (1.0 < v <= 110.0):
            continue
        cell = r["cell_id"] if r["cell_id"] in meta.index else re.sub(r"_T\d+$", "", r["cell_id"])
        if cell not in meta.index:
            continue
        mm = meta.loc[cell]
        t = num(re.search(r"(-?\d+)\s*°?\s*C\b(?!\w)", cond).group(1)) if re.search(r"(-?\d+)\s*°\s*C", cond) else None
        rows.append({"cell": cell, "paper": mm["paper"], "class": mm["class"], "retention_pct": v, "n_cycles": n,
                     "loss_100": (100.0 - v) / n * 100.0,                       # % of the initial capacity per 100 cycles
                     "log_loss_100": -100.0 * math.log(v / 100.0) / n * 100.0,  # same, compounding
                     "condition": r["condition"],
                     "cond_T": t, "li_metal": mm["li_metal"], "format": mm["format"], "dopant": mm["dopant"],
                     "loading_S_mg_cm2": mm["loading_S_mg_cm2"], "temperature_C": mm["temperature_C"], "year": mm["year"]})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ model-free decomposition (curve registration)
def register(q_ref, v_ref, q, v, lo=0.05, hi=0.90, n=80, s_bounds=(0.25, 1.8)):
    """Two-number registration of a discharge curve on the reference curve of the same cell and current:
    V(q) ~ V_ref(q / s) - delta, least squares in voltage over lo..hi of the curve's own end capacity.
    s = capacity-axis stretch (active material left, 1 = reference), delta = uniform voltage loss [V].  This is the
    model-free analogue of the network fit (active sulfur w_rel and extra voltage loss dV): no model, no rate fit.
    Returns dict(s, dV_mV, rms_mV, cover) or None when the curves do not overlap enough."""
    q_ref, v_ref, q, v = (np.asarray(a, float) for a in (q_ref, v_ref, q, v))
    o = np.argsort(q_ref)
    q_ref, v_ref = q_ref[o], v_ref[o]
    o = np.argsort(q)
    q, v = q[o], v[o]
    qe, qre, qr0 = q[-1], q_ref[-1], q_ref[0]
    x = np.linspace(max(lo * qe, q[0]), hi * qe, n)
    y = np.interp(x, q, v)

    def cost(s):
        xr = x / s
        ok = (xr >= qr0) & (xr <= qre)
        if ok.sum() < 0.7 * n:
            return np.inf, np.nan, 0.0
        r = np.interp(xr[ok], q_ref, v_ref) - y[ok]
        d = float(np.mean(r))
        return float(np.sqrt(np.mean((r - d) ** 2))), d, float(ok.mean())

    grid = np.exp(np.linspace(math.log(s_bounds[0]), math.log(s_bounds[1]), 241))
    c = np.array([cost(s)[0] for s in grid])
    if not np.isfinite(c).any():
        return None
    j = int(np.nanargmin(np.where(np.isfinite(c), c, np.nan)))
    a, b = grid[max(j - 1, 0)], grid[min(j + 1, len(grid) - 1)]
    for _ in range(40):                                   # golden-section refinement
        m1, m2 = b - 0.618 * (b - a), a + 0.618 * (b - a)
        if cost(m1)[0] <= cost(m2)[0]:
            b = m2
        else:
            a = m1
    s = 0.5 * (a + b)
    rms, d, cov = cost(s)
    if not np.isfinite(rms):
        s = grid[j]
        rms, d, cov = cost(s)
    # end capacity implied by the two numbers: the reference curve, stretched by s and lowered by delta, reaches the
    # end voltage of this curve at x_delta of the reference capacity (1 when the reference never gets that low)
    v_end = float(v[-1])
    below = np.nonzero(v_ref <= v_end + d)[0]
    x_delta = float(q_ref[below[0]] / qre) if len(below) else 1.0
    return {"s": float(s), "dV_mV": 1e3 * d, "rms_mV": 1e3 * rms, "cover": cov, "x_delta": x_delta,
            "edge": bool(s <= s_bounds[0] * 1.02 or s >= s_bounds[1] * 0.98)}


def registered_series(K, meta, min_span=20, max_rms=25.0, types=("cycling",), ref_min_cycle=2, attempts=None):
    """Model-free decomposition of every cycling series: each cycle >= ref_min_cycle is registered on the series' first
    such cycle (register()).  A cycle counts when the registration misfit is <= max_rms mV (same threshold as the
    network fits) and the stretch is not at a bound.  Returns (series DataFrame, long DataFrame).

    The series table counts the rejected later cycles by reason (n_no_overlap, n_edge, n_rms; one reason per cycle,
    in this order of precedence), so that the counts of a selection table come from the same pass as the results.
    When `attempts` is a list, one record per attempted later cycle is appended to it (series, reference curve,
    evaluated curve, outcome)."""
    grp = defaultdict(dict)
    for k in K:
        if k["type"] not in types or k["direction"] != "discharge" or k["cycle"] is None:
            continue
        key = (k["cell"], k["test"], None if k["i"] is None else round(k["i"], 6), k["basis"])
        cur = grp[key].get(k["cycle"])
        if cur is None or (cur["qc"] != "ok" and k["qc"] == "ok"):
            grp[key][k["cycle"]] = k
    out, long = [], []
    labels = series_labels(list(grp))
    for (cell, test, i, basis), d in grp.items():
        if cell not in meta.index:
            continue
        label, sid = labels[(cell, test, i, basis)], series_id(cell, test, i, basis)
        qe = {c: float(np.max(d[c]["q"])) for c in d}
        cyc = sorted(c for c in d if c >= ref_min_cycle)
        cyc = [c for c in cyc if not any(qe[c] < OUTLIER_Q * qe[c2] for c2 in cyc if c2 > c)]
        if len(cyc) < 2:
            continue
        ref = cyc[0]
        kr = d[ref]
        m = meta.loc[cell]
        g_s = kr["g_s_per_g_basis"]
        rows = [{"cycle": ref, "s": 1.0, "dV": 0.0, "rms": 0.0, "q_rel": 1.0, "x_delta": 1.0}]
        n_bad = 0
        why = {"no_overlap": 0, "edge": 0, "rms": 0}
        for c in cyc[1:]:
            g = register(kr["q"], kr["V"], d[c]["q"], d[c]["V"])
            outcome = "no_overlap" if g is None else "edge" if g["edge"] else "rms" if g["rms_mV"] > max_rms else "accepted"
            if attempts is not None:
                attempts.append({"series_id": sid, "cell": cell, "paper": meta.loc[cell]["paper"], "test": test, "i_mA_g": i,
                                 "basis": basis, "ref_cycle": ref, "reference_curve_id": kr.get("curve"), "cycle": c,
                                 "curve_id": d[c].get("curve"), "outcome": outcome,
                                 "s": np.nan if g is None else g["s"], "dV_mV": np.nan if g is None else g["dV_mV"],
                                 "rms_mV": np.nan if g is None else g["rms_mV"]})
            if outcome != "accepted":
                n_bad += 1
                why[outcome] += 1
                continue
            rows.append({"cycle": c, "s": g["s"], "dV": g["dV_mV"], "rms": g["rms_mV"], "q_rel": qe[c] / qe[ref],
                         "x_delta": g["x_delta"]})
        rec = {"cell": cell, "paper": m["paper"], "class": m["class"], "test": test, "i_mA_g": i, "basis": basis,
               "series": label, "series_id": sid,
               "i_per_gS": (i / g_s) if (i and g_s) else np.nan, "q_ref_per_gS": (qe[ref] / g_s) if g_s else np.nan,
               "ref_cycle": ref, "n_good": len(rows), "n_bad": n_bad, "n_no_overlap": why["no_overlap"], "n_edge": why["edge"],
               "n_rms": why["rms"], "usable": len(rows) >= 2,
               "ref_partial": bool(float(np.min(kr["q"])) > 0.15 * qe[ref])}
        for k in ("year", "salt", "separator", "dopant", "s_frac", "loading_S_mg_cm2", "li_thickness_um", "es_ratio",
                  "temperature_C", "format", "synthesis_T_C", "li_metal", "electrode", "material"):
            rec[k] = m[k]
        if len(rows) >= 2:
            cy = [r["cycle"] for r in rows]
            s_, dv, q = [r["s"] for r in rows], [r["dV"] for r in rows], [r["q_rel"] for r in rows]
            rec.update({"last_cycle": cy[-1], "span": cy[-1] - ref, "s_last": s_[-1], "dV_last": dv[-1], "q_last": q[-1],
                        "s_loss_100": -100.0 * slope_per_100(cy, s_, min_span), "q_loss_100": -100.0 * slope_per_100(cy, q, min_span),
                        "dV_100": slope_per_100(cy, dv, min_span), "median_rms": float(np.median([r["rms"] for r in rows[1:]]))})
            for h in (50, 100, 200):
                rec[f"s_loss_at{h}"] = 100.0 * (1.0 - at_horizon(cy, s_, ref, h))
                rec[f"q_loss_at{h}"] = 100.0 * (1.0 - at_horizon(cy, q, ref, h))
                rec[f"dV_at{h}"] = at_horizon(cy, dv, ref, h)
            for r in rows:
                long.append({"cell": cell, "paper": m["paper"], "class": m["class"], "series": label, "series_id": sid,
                             "test": test, "i_mA_g": i, "basis": basis, "cycle": r["cycle"],
                             "dn": r["cycle"] - ref, "s": r["s"], "dV": r["dV"], "q_rel": r["q_rel"], "rms": r["rms"],
                             "x_delta": r["x_delta"], "ref_cycle": ref})
        out.append(rec)
    L = pd.DataFrame(long)
    check_unique(L)
    return pd.DataFrame(out), L
