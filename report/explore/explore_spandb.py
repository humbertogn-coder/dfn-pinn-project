"""Exploration of SPAN-DB beyond the network fits (2026-11-27): information not used so far and new conclusions.

Everything here is MODEL-FREE unless a section says otherwise: digitized discharge AND charge curves, the registration
of datasets.register (stretch of the capacity axis + uniform voltage loss), and the saved results of the network fits
(report/spandb/analysis_v5_final.csv) only for comparison.  Papers are the unit of inference wherever a p-value is
given (mixed models with a random effect per paper, per-paper medians, or sign tests over papers).

  E1  what the capacity fade is made of (active material vs voltage loss) and how the first cycles differ
  E2  charge curves: is the extra voltage loss a polarization? hysteresis at zero current; the fitted resistance
      against the charge branch (never used in the fits)
  E3  midpoint potential (charge + discharge) against synthesis temperature, sulfur content and doping
  E4  first cycle: irreversible capacity, discharge vs charge voltage, LiNO3
  E5  what goes with fast or slow fade (screen with papers as clusters, Benjamini-Hochberg) and within-paper pairs
  E6  rate tests without a model: capacity and curve compression against the current
  E7  caveats of the fitted parameters: Z_CC against k0_1, step potentials against the midpoint, reported EIS
  E8  reversible capacity against the sulfur content
  E9  tests that were not run at room temperature: what the room-temperature rule of the fits changed
  E10 the main model-free results again with every test, whatever its temperature

Since 2026-11-27 every section uses the tests at room temperature only (15-35 degC or no stated temperature).

    python report/explore/explore_spandb.py --spandb <SPAN-DB folder>

Outputs: report/explore/explore_spandb.json, tables/*.csv, figures/exp_*.png
"""
import argparse
import itertools
import re
import warnings
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
import statsmodels.api as sm  # noqa: E402
import statsmodels.formula.api as smf  # noqa: E402

import common as C  # noqa: E402
import datasets as D  # noqa: E402

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#E6E6E6", "axes.axisbelow": True, "legend.frameon": False})


def nscore(x):
    r = stats.rankdata(x)
    return stats.norm.ppf((r - 0.5) / len(r))


def q3(x):
    x = pd.Series(x).dropna()
    return [float(x.quantile(.25)), float(x.median()), float(x.quantile(.75))] if len(x) else [np.nan] * 3


def mixed(df, y, x, rank=False):
    """Slope of y on x with a random intercept per paper (optionally on normal scores of both)."""
    d = df[[y, x, "paper"]].dropna()
    if len(d) < 12 or d.paper.nunique() < 6 or d[x].nunique() < 2:
        return None
    if rank:
        d = d.assign(**{y: nscore(d[y]), x: (nscore(d[x]) if d[x].nunique() > 2 else d[x])})
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = smf.mixedlm(f"{y} ~ {x}", d, groups=d["paper"]).fit(reml=True)
        ci = m.conf_int().loc[x]
        return {"n": int(len(d)), "papers": int(d.paper.nunique()), "slope": float(m.params[x]),
                "ci95": [float(ci[0]), float(ci[1])], "p": float(m.pvalues[x])}
    except Exception:                                                    # noqa: BLE001
        return None


def known_class_flag(df, cls):
    """Indicator of one electrolyte class; NaN when the class is not reported, so that class contrasts compare known
    classes only (the rows drop out in two() and mixed())."""
    return pd.Series(np.where(df["class"] == "not reported", np.nan, (df["class"] == cls).astype(float)), index=df.index)


def two(df, flag, y):
    """Group with flag True against the rest: medians, Mann-Whitney by rows and by per-paper medians."""
    d = df[[flag, y, "paper"]].dropna()
    a, b = d[d[flag].astype(bool)][y], d[~d[flag].astype(bool)][y]
    if len(a) < 3 or len(b) < 3:
        return None
    pp = d.assign(f=d[flag].astype(bool)).groupby(["paper", "f"])[y].median().reset_index()
    pa, pb = pp[pp.f][y], pp[~pp.f][y]
    return {"n_true": int(len(a)), "n_false": int(len(b)), "papers_true": int(len(pa)), "papers_false": int(len(pb)),
            "median_true": float(a.median()), "median_false": float(b.median()),
            "p_rows": float(stats.mannwhitneyu(a, b).pvalue),
            "p_papers": float(stats.mannwhitneyu(pa, pb).pvalue) if len(pa) >= 3 and len(pb) >= 3 else None}


def bh(pvals):
    """Benjamini-Hochberg q-values."""
    p = np.asarray(pvals, float)
    o = np.argsort(p)
    q = np.empty_like(p)
    prev = 1.0
    for rank, i in enumerate(o[::-1]):
        k = len(p) - rank
        prev = min(prev, p[i] * len(p) / k)
        q[i] = prev
    return q


# =============================================================================================== E1
def e1_fade(K, meta):
    G, GL = D.registered_series(K, meta, ref_min_cycle=10)
    g = G[G.usable].copy()
    gl = GL[GL.dn > 0].copy()
    out = {"reference": "first cycle >= 10", "series": int(len(g)), "cells": int(g.cell.nunique()), "papers": int(g.paper.nunique()),
           "later_cycles": int(len(gl)), "median_misfit_mV": float(gl.rms.median())}
    # exact split of the capacity lost at the last good cycle: 1 - q = (1 - s) + s (1 - x_delta) + residual
    last = gl.sort_values("cycle").groupby(["cell", "series"]).last().reset_index()
    a = last[last.q_rel <= 0.90].copy()
    a["loss"] = 1 - a.q_rel
    a["part_material"] = (1 - a.s) / a.loss
    a["part_voltage"] = a.s * (1 - a.x_delta) / a.loss
    a["part_rest"] = 1 - a.part_material - a.part_voltage
    out["split_of_capacity_loss"] = {
        "series_with_10pct_loss": int(len(a)), "papers": int(a.paper.nunique()),
        "share_active_material_q25_med_q75": q3(a.part_material), "share_voltage_loss_q25_med_q75": q3(a.part_voltage),
        "share_unexplained_q25_med_q75": q3(a.part_rest),
        "share_active_material_median_ci95_boot_papers": C.cluster_boot(a, lambda d: d.part_material.median(), n=2000),
        "series_mostly_material": float((a.part_material > 0.5).mean()), "series_mostly_voltage": float((a.part_voltage > 0.5).mean()),
        "by_class": {cl: {"n": int(len(d)), "papers": int(d.paper.nunique()), "share_active_material": float(d.part_material.median())}
                     for cl, d in a.groupby("class") if len(d) >= 5}}
    a["carb"] = known_class_flag(a, "carbonate")
    out["split_of_capacity_loss"]["carbonate_vs_other_share"] = two(a, "carb", "part_material")
    # typical rates (the per-100-cycle rate falls with the length of the test: compare like with like)
    gt = g[g.s_loss_100.notna()]
    out["rates_per_100_cycles"] = {
        "series": int(len(gt)), "active_material_loss_q25_med_q75": q3(gt.s_loss_100), "capacity_loss_q25_med_q75": q3(gt.q_loss_100),
        "voltage_loss_mV_q25_med_q75": q3(gt.dV_100),
        "by_span": {f"{lo}-{hi}": {"n": int(len(d)), "active_material_loss": float(d.s_loss_100.median()), "voltage_loss_mV": float(d.dV_100.median())}
                    for lo, hi in ((20, 60), (60, 150), (150, 400), (400, 3000)) for d in [gt[(gt.span >= lo) & (gt.span < hi)]] if len(d) >= 5},
        "spearman_rate_vs_span": {"active_material": float(stats.spearmanr(gt.s_loss_100, gt.span).statistic),
                                  "voltage": float(stats.spearmanr(gt.dV_100, gt.span).statistic)}}
    # first cycles: series referenced at cycle 2 or 3 -> the two numbers do not close the capacity balance
    G2, GL2 = D.registered_series(K, meta, ref_min_cycle=2)
    e = GL2[(GL2.ref_cycle <= 3) & (GL2.cycle >= 4) & (GL2.cycle <= 15)]
    e = e.groupby(["cell", "series"]).agg(s=("s", "mean"), dV=("dV", "mean"), q=("q_rel", "mean"), x=("x_delta", "mean"),
                                           paper=("paper", "first")).reset_index()
    late = GL[(GL.dn > 0)]
    out["first_cycles"] = {
        "series_referenced_at_cycle_2_or_3_with_cycles_4_to_15": int(len(e)), "papers": int(e.paper.nunique()),
        "capacity_rel_q25_med_q75": q3(e.q), "stretch_q25_med_q75": q3(e.s), "voltage_loss_mV_q25_med_q75": q3(e.dV),
        "capacity_balance_residual_q25_med_q75": q3(e.q - e.s * e.x),
        "same_residual_when_referenced_from_cycle_10_q25_med_q75": q3(late.q_rel - late.s * late.x_delta),
        "note": "between cycle 2 and cycles 4-15 the capacity falls while the curve moves up and stretches: a change of "
                "shape (activation still going on), not a loss of material plus a voltage loss"}
    return out, g, GL


# =============================================================================================== E2
def e2_charge(K, meta, fits):
    # --- cycling: pairs of charge and discharge curves of the same cycle
    grp = defaultdict(dict)
    for k in K:
        if k["type"] != "cycling" or k["cycle"] is None or k["cell"] not in meta.index:
            continue
        key = (k["cell"], k["test"], None if k["i"] is None else round(k["i"], 6), k["basis"])
        grp[key].setdefault(k["cycle"], {})[k["direction"]] = k
    rows = []
    for key, d in grp.items():
        for c in sorted(d):
            if len(d[c]) < 2:
                continue
            vd = D.mean_voltage(d[c]["discharge"]["q"], d[c]["discharge"]["V"])
            vc = D.mean_voltage(d[c]["charge"]["q"], d[c]["charge"]["V"])
            if np.isfinite(vd) and np.isfinite(vc):
                rows.append({"cell": key[0], "test": key[1], "i": key[2], "cycle": c, "vd": vd, "vc": vc,
                             "paper": meta.loc[key[0], "paper"], "class": meta.loc[key[0], "class"]})
    P = pd.DataFrame(rows)
    out = {"cycling": {"cycles_with_both_branches": int(len(P)), "cells": int(P.cell.nunique()), "papers": int(P.paper.nunique())}}
    for rm, name in ((10, "after_cycle_10"), (2, "from_cycle_2")):
        ch = []
        for (cell, test, i), d in P[P.cycle >= rm].groupby(["cell", "test", "i"], dropna=False):
            d = d.sort_values("cycle")
            r = d.iloc[0]
            for _, x in d.iloc[1:].iterrows():
                ch.append({"cell": cell, "paper": r.paper, "class": r["class"], "ref": r.cycle, "cycle": x.cycle,
                           "d_dis": 1e3 * (r.vd - x.vd), "d_chg": 1e3 * (x.vc - r.vc)})
        Q = pd.DataFrame(ch)
        big = Q[Q.d_dis.abs() >= 20]
        ratio = big.d_chg / big.d_dis
        per_paper = big.assign(same=np.sign(big.d_dis) == np.sign(big.d_chg)).groupby("paper").same.mean()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = smf.mixedlm("d_chg ~ d_dis", Q, groups=Q["paper"]).fit()
        ts = stats.theilslopes(Q.d_chg, Q.d_dis)
        out["cycling"][name] = {
            "later_cycles": int(len(Q)), "series": int(Q.cell.nunique()), "papers": int(Q.paper.nunique()),
            "median_discharge_voltage_loss_mV": float(Q.d_dis.median()), "median_charge_voltage_rise_mV": float(Q.d_chg.median()),
            "spearman": float(stats.spearmanr(Q.d_dis, Q.d_chg).statistic),
            "cycles_with_20mV_change": int(len(big)), "charge_moves_opposite_ie_polarization": int((np.sign(big.d_dis) == np.sign(big.d_chg)).sum()),
            "share_polarization_like": float((np.sign(big.d_dis) == np.sign(big.d_chg)).mean()),
            "papers_with_majority_polarization_like": [int((per_paper > 0.5).sum()), int(len(per_paper))],
            "ratio_charge_rise_over_discharge_loss_q25_med_q75": q3(ratio),
            "mixed_slope": float(m.params["d_dis"]), "mixed_intercept_mV": float(m.params["Intercept"]),
            "theil_sen_slope_ci": [float(ts[0]), float(ts[2]), float(ts[3])]}
        if rm == 10:
            Qkeep = Q
            out["cycling"][name]["midpoint_shift_mV_q25_med_q75"] = q3(0.5 * (Q.d_chg - Q.d_dis))
            out["cycling"][name]["gap_growth_mV_q25_med_q75"] = q3(Q.d_chg + Q.d_dis)
            out["cycling"][name]["by_class_share_polarization_like"] = {
                cl: {"n": int(len(d)), "share": float((np.sign(d.d_dis) == np.sign(d.d_chg)).mean())} for cl, d in big.groupby("class") if len(d) >= 10}
    # first cycles: both branches between cycle 2 and cycles 4-15
    e = []
    for (cell, test, i), d in P.groupby(["cell", "test", "i"], dropna=False):
        r = d[d.cycle == 2]
        x = d[(d.cycle >= 4) & (d.cycle <= 15)]
        if len(r) and len(x):
            e.append({"cell": cell, "paper": r.paper.iloc[0], "d_dis_up": 1e3 * (x.vd.mean() - r.vd.iloc[0]), "d_chg_up": 1e3 * (x.vc.mean() - r.vc.iloc[0])})
    E = pd.DataFrame(e)
    out["cycling"]["cycle_2_to_cycles_4_15"] = {"series": int(len(E)), "papers": int(E.paper.nunique()),
                                                "discharge_voltage_change_mV_q25_med_q75": q3(E.d_dis_up),
                                                "charge_voltage_change_mV_q25_med_q75": q3(E.d_chg_up),
                                                "midpoint_change_mV_q25_med_q75": q3(0.5 * (E.d_dis_up + E.d_chg_up))}
    # --- rate tests: gap between the branches against the current
    grp = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for k in K:
        if k["type"] == "rate" and k["i"] is not None and k["cell"] in meta.index:
            grp[(k["cell"], k["test"], k["basis"])][round(k["i"], 6)][k["direction"]].append(k)
    rows = []
    for (cell, test, basis), d in grp.items():
        m = meta.loc[cell]
        pts = []
        for i, dd in d.items():
            if "charge" not in dd or "discharge" not in dd:
                continue
            dis = sorted(dd["discharge"], key=lambda r: (r["cycle"] == 1, r["cycle"] or 1e9))[0]
            chg = sorted(dd["charge"], key=lambda r: (r["cycle"] != dis["cycle"], r["cycle"] == 1))[0]
            vd, vc = D.mean_voltage(dis["q"], dis["V"]), D.mean_voltage(chg["q"], chg["V"])
            if np.isfinite(vd) and np.isfinite(vc):
                pts.append((i, vd, vc, dis["g_s_per_g_basis"]))
        if len(pts) < 2:
            continue
        pts.sort()
        i = np.array([p[0] for p in pts]); vd = np.array([p[1] for p in pts]); vc = np.array([p[2] for p in pts])
        g_s, load = pts[0][3], m.loading_S_mg_cm2
        li = m.anode_reference == "Li"                    # potentials only on the lithium scale (gap and slopes do not need it)
        rec = {"cell": cell, "paper": m.paper, "class": m["class"], "dopant": m.dopant, "n_currents": len(pts),
               "gap_slowest_V": float(vc[0] - vd[0]), "midpoint_slowest_V": float(0.5 * (vc[0] + vd[0])) if li else np.nan,
               "vd_slowest_V": float(vd[0]) if li else np.nan, "vc_slowest_V": float(vc[0]) if li else np.nan, "s_frac": m.s_frac,
               "synthesis_T_C": m.synthesis_T_C, "loading_S_mg_cm2": load, "i_slowest_per_gS": float(i[0] / g_s) if g_s else np.nan}
        if g_s and load and np.isfinite(load):
            j = i / g_s * load / 1000.0                               # mA/cm2
            if len(pts) >= 3:
                b, a0 = np.polyfit(j, vc - vd, 1)
                rec.update({"R_gap_ohm_cm2": 1e3 * b / 2, "gap_zero_current_V": float(a0),
                            "R_discharge_ohm_cm2": -1e3 * np.polyfit(j, vd, 1)[0], "R_charge_ohm_cm2": 1e3 * np.polyfit(j, vc, 1)[0]})
            else:
                dj = j[-1] - j[0]
                rec.update({"R_gap_ohm_cm2": 1e3 * ((vc - vd)[-1] - (vc - vd)[0]) / dj / 2,
                            "gap_zero_current_V": float((vc - vd)[0] - ((vc - vd)[-1] - (vc - vd)[0]) / dj * j[0]),
                            "R_discharge_ohm_cm2": -1e3 * (vd[-1] - vd[0]) / dj, "R_charge_ohm_cm2": 1e3 * (vc[-1] - vc[0]) / dj})
        rows.append(rec)
    H = pd.DataFrame(rows)
    out["rate_tests"] = {"cells": int(len(H)), "papers": int(H.paper.nunique()),
                         "gap_slowest_current_V_q25_med_q75": q3(H.gap_slowest_V),
                         "cells_with_resistance": int(H.R_gap_ohm_cm2.notna().sum()),
                         "gap_zero_current_V_q25_med_q75": q3(H.gap_zero_current_V),
                         "R_from_gap_ohm_cm2_q25_med_q75": q3(H.R_gap_ohm_cm2),
                         "R_charge_over_R_discharge_median": float((H.R_charge_ohm_cm2 / H.R_discharge_ohm_cm2).median())}
    mm = H.merge(fits, on="cell", suffixes=("", "_fit"))
    val = {}
    for name, sel in (("all_fitted", mm), ("fit_within_25mV", mm[mm.good]), ("described", mm[mm.described])):
        d = sel[["Z_cell_ohm_cm2", "R_charge_ohm_cm2", "R_gap_ohm_cm2", "paper"]].dropna()
        if len(d) >= 8:
            r = stats.spearmanr(d.Z_cell_ohm_cm2, d.R_charge_ohm_cm2)
            val[name] = {"cells": int(len(d)), "papers": int(d.paper.nunique()), "spearman_Z_vs_R_charge": float(r.statistic),
                         "p": float(r.pvalue), "spearman_Z_vs_R_gap": float(stats.spearmanr(d.Z_cell_ohm_cm2, d.R_gap_ohm_cm2).statistic),
                         "median_Z_fit": float(d.Z_cell_ohm_cm2.median()), "median_R_charge": float(d.R_charge_ohm_cm2.median()),
                         "Z_over_R_charge_q25_med_q75": q3(d.Z_cell_ohm_cm2 / d.R_charge_ohm_cm2)}
    out["fitted_resistance_vs_charge_branch"] = val
    return out, H, Qkeep, mm


def e2_pairs(K, meta, fits, spandb):
    """Same electrode, two electrolytes (pairs of report/spandb/analysis_v5_final.json): does the difference of the
    fitted Z agree with the difference of the model-free resistances (slope of the mean voltage against the current
    density, discharge branch and charge branch)?"""
    import json
    AN = json.loads((C.ROOT / "report" / "spandb" / "analysis_v5_rt.json").read_text())
    import lispan_spandb_fit as F
    db = F.load_db(spandb)
    grp = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for k in K:
        if k["type"] == "rate" and k["i"] is not None and k["cell"] in meta.index:
            grp[(k["cell"], k["test"], k["basis"])][round(k["i"], 6)][k["direction"]].append(k)
    R = {}
    # room-temperature tests first (a cell can have a rate test at -10 degC and one at 22 degC), then most currents
    order = sorted(grp.items(), key=lambda kv: (not F.is_room_temperature(F.test_temperature(db, kv[0][1])), -len(kv[1])))
    for (cell, test, basis), d in order:
        if cell in R:
            continue
        load = meta.loc[cell, "loading_S_mg_cm2"]
        rec = {"test_temperature_C": F.test_temperature(db, test)}
        for name, direction, sgn in (("R_discharge", "discharge", -1.0), ("R_charge", "charge", 1.0)):
            pts = []
            for i, dd in d.items():
                if direction in dd:
                    ks = [k for k in dd[direction] if k["cycle"] != 1] or dd[direction]
                    k = sorted(ks, key=lambda r: (r["cycle"] or 1e9))[0]
                    v = D.mean_voltage(k["q"], k["V"])
                    if np.isfinite(v):
                        pts.append((i, v, k["g_s_per_g_basis"]))
            if len(pts) >= 2 and pts[0][2] and load and np.isfinite(load):
                pts.sort()
                j = np.array([x[0] for x in pts]) / pts[0][2] * load / 1000.0
                rec[name] = float(sgn * 1e3 * np.polyfit(j, np.array([x[1] for x in pts]), 1)[0])
                rec[name + "_n"] = len(pts)
        if "R_discharge" in rec or "R_charge" in rec:
            R[cell] = rec
    rows = []
    for pr in AN["D_pairs"]:
        if pr["kind"] not in ("electrolyte", "additive", "electrolyte+additive"):
            continue
        z = pr["diffs"].get("Z_fit_ohm_cm2", {})
        ra, rb = R.get(pr["a"], {}), R.get(pr["b"], {})
        rows.append({"paper": pr["paper_name"], "a": pr["a"], "b": pr["b"], "kind": pr["kind"], "dZ_fit": z.get("diff"), "z_score": z.get("z"),
                     "model_free_test_temperature_C": ra.get("test_temperature_C"),
                     "dR_discharge": (rb["R_discharge"] - ra["R_discharge"]) if "R_discharge" in ra and "R_discharge" in rb else np.nan,
                     "dR_charge": (rb["R_charge"] - ra["R_charge"]) if "R_charge" in ra and "R_charge" in rb else np.nan})
    P = pd.DataFrame(rows)
    out = {"pairs_electrolyte_or_additive": int(len(P))}
    for col in ("dR_charge", "dR_discharge"):
        d = P.dropna(subset=["dZ_fit", col])
        d = d[d.dZ_fit.abs() >= 1.0]
        r = stats.spearmanr(d.dZ_fit, d[col])
        out[col] = {"pairs": int(len(d)), "same_sign": int((np.sign(d.dZ_fit) == np.sign(d[col])).sum()), "spearman": float(r.statistic), "p": float(r.pvalue)}
    out["rows"] = P.to_dict("records")
    return out


# =============================================================================================== E3
def midpoint_all_tests(K, meta):
    """One row per cell: the slowest current among the cycles 5-50 that have both branches (any test type)."""
    grp = defaultdict(dict)
    for k in K:
        if k["cycle"] is None or k["cell"] not in meta.index or k["type"] not in ("cycling", "rate", "other"):
            continue
        grp[(k["cell"], k["test"], None if k["i"] is None else round(k["i"], 6), k["basis"])].setdefault(k["cycle"], {})[k["direction"]] = k
    rows = []
    for key, d in grp.items():
        for c in sorted(d):
            if len(d[c]) < 2 or not (5 <= c <= 50):
                continue
            vd = D.mean_voltage(d[c]["discharge"]["q"], d[c]["discharge"]["V"])
            vc = D.mean_voltage(d[c]["charge"]["q"], d[c]["charge"]["V"])
            if not (np.isfinite(vd) and np.isfinite(vc)):
                continue
            m = meta.loc[key[0]]
            if m.anode_reference != "Li":                 # Li-In anode: the voltage is not on the lithium scale
                continue
            ips = d[c]["discharge"]["i_per_gS"]
            rows.append({"cell": key[0], "paper": m.paper, "cycle": c, "midpoint_V": 0.5 * (vd + vc), "gap_V": vc - vd, "vd_V": vd, "vc_V": vc,
                         "i_per_gS": ips if ips else np.nan, "synthesis_T_C": m.synthesis_T_C, "s_frac": m.s_frac, "dopant": m.dopant,
                         "class": m["class"]})
            break
    P = pd.DataFrame(rows)
    return P.sort_values("i_per_gS", na_position="last").groupby("cell").first().reset_index()


def mv(m):
    """mixed() result with the slope and its interval in mV."""
    return None if m is None else {**m, "slope": 1e3 * m["slope"], "ci95": [1e3 * v for v in m["ci95"]]}


def s_content_checks(P):
    """Versions of "the midpoint rises with the sulfur content" (slopes in mV per wt % of sulfur)."""
    d = P.dropna(subset=["s_frac", "midpoint_V"])

    def slope(dd):
        m = mixed(dd, "midpoint_V", "s_frac")
        return None if m is None else {"n": m["n"], "papers": m["papers"], "slope": 10.0 * m["slope"],
                                       "ci95": [10.0 * v for v in m["ci95"]], "p": m["p"]}

    out = {"all": slope(d), "undoped": slope(d[d.dopant == "none"]),
           "S_content_35_to_55_wtpct": slope(d[(d.s_frac >= 0.35) & (d.s_frac <= 0.55)]),
           "midpoint_at_least_1p8_V": slope(d[d.midpoint_V >= 1.8]),
           "midpoint_1p9_to_2p2_V": slope(d[(d.midpoint_V >= 1.9) & (d.midpoint_V <= 2.2)])}
    for name, dd in (("per_paper_medians", d), ("per_paper_medians_undoped", d[d.dopant == "none"])):
        pp = dd.groupby("paper")[["midpoint_V", "s_frac"]].median()
        r = stats.spearmanr(pp.midpoint_V, pp.s_frac)
        ts = stats.theilslopes(pp.midpoint_V, pp.s_frac)
        out[name] = {"papers": int(len(pp)), "spearman": float(r.statistic), "p": float(r.pvalue),
                     "theil_sen_slope": 10.0 * float(ts[0]), "theil_sen_ci95": [10.0 * float(ts[2]), 10.0 * float(ts[3])]}
    # inside the papers that report cells with different sulfur contents
    g = d.groupby("paper")
    ok = g.s_frac.transform("nunique") > 1
    dx = (d.s_frac - g.s_frac.transform("mean"))[ok]
    dy = (d.midpoint_V - g.midpoint_V.transform("mean"))[ok]
    b = float((dx * dy).sum() / (dx ** 2).sum())
    n, npap = int(ok.sum()), int(d[ok].paper.nunique())
    se = float(np.sqrt(((dy - b * dx) ** 2).sum() / max(n - npap - 1, 1) / (dx ** 2).sum()))
    sl = np.array([np.polyfit(gg.s_frac, gg.midpoint_V, 1)[0] for _, gg in d[ok].groupby("paper")])
    out["within_paper"] = {"cells": n, "papers": npap, "slope": 10.0 * b, "se": 10.0 * se,
                           "p": float(2 * stats.t.sf(abs(b / se), n - npap - 1)),
                           "papers_with_positive_slope": [int((sl > 0).sum()), int(len(sl))]}
    return out


def e3_midpoint(H, K, meta):
    out = {"rate_tests_slowest_current": {"cells": int(len(H)), "papers": int(H.paper.nunique())},
           "cells": int(len(H)), "papers": int(H.paper.nunique()), "midpoint_V_q25_med_q75": q3(H.midpoint_slowest_V)}
    # larger sample: every test with both branches at a cycle between 5 and 50
    P = midpoint_all_tests(K, meta)
    big = {"cells": int(len(P)), "papers": int(P.paper.nunique()), "midpoint_V_q25_med_q75": q3(P.midpoint_V), "gap_V_q25_med_q75": q3(P.gap_V),
           "slopes_in_mV": "per degC of synthesis temperature, or per unit weight fraction of sulfur (divide by 100 for mV per wt %)"}
    for y in ("midpoint_V", "vd_V", "vc_V", "gap_V"):
        for x in ("synthesis_T_C", "s_frac"):
            d = P[[y, x, "paper"]].dropna()
            r = stats.spearmanr(d[y], d[x])
            big[f"{y}_vs_{x}"] = {"spearman": float(r.statistic), "p_spearman": float(r.pvalue), "mixed": mv(mixed(d, y, x))}
    und = P[P.dopant == "none"]
    big["undoped_midpoint_vs_s_frac"] = mv(mixed(und, "midpoint_V", "s_frac"))
    big["undoped_midpoint_vs_synthesis_T_C"] = mv(mixed(und, "midpoint_V", "synthesis_T_C"))
    d = P[["midpoint_V", "synthesis_T_C", "s_frac", "paper"]].dropna()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("midpoint_V ~ synthesis_T_C + s_frac", d, groups=d["paper"]).fit()
    big["joint_model_T_and_S"] = {"n": int(len(d)), "papers": int(d.paper.nunique()),
                                  "slope_T_mV_per_C": 1e3 * float(m.params["synthesis_T_C"]), "p_T": float(m.pvalues["synthesis_T_C"]),
                                  "slope_S_mV_per_wtpct": 10.0 * float(m.params["s_frac"]), "p_S": float(m.pvalues["s_frac"]),
                                  "spearman_T_vs_S": float(stats.spearmanr(d.synthesis_T_C, d.s_frac).statistic)}
    big["midpoint_by_S_content"] = {str(k): {"cells": int(len(v)), "papers": int(v.paper.nunique()), "midpoint_V": float(v.midpoint_V.median())}
                                    for k, v in P.dropna(subset=["s_frac"]).assign(b=lambda x: pd.cut(x.s_frac, [0, 0.35, 0.40, 0.45, 0.50, 1.0])).groupby("b", observed=True)}
    big["robustness_of_the_S_content_trend"] = s_content_checks(P)
    hh = P[P.dopant.isin(["Se", "Te", "none"])].assign(SeTe=lambda x: x.dopant != "none")
    big["Se_Te_vs_undoped"] = {y: two(hh, "SeTe", y) for y in ("midpoint_V", "gap_V")}
    d = P.dropna(subset=["s_frac"]).assign(SeTe=lambda x: x.dopant.isin(["Se", "Te"]).astype(int))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("midpoint_V ~ s_frac + SeTe", d, groups=d["paper"]).fit()
    big["Se_Te_with_S_content"] = {"n": int(len(d)), "papers": int(d.paper.nunique()), "SeTe_mV": 1e3 * float(m.params["SeTe"]),
                                   "p_SeTe": float(m.pvalues["SeTe"]), "slope_S_mV_per_wtpct": 10.0 * float(m.params["s_frac"]),
                                   "p_S": float(m.pvalues["s_frac"])}
    big["dilute_ether_vs_rest_gap"] = two(P.assign(f=P["class"] == "ether (dilute)"), "f", "gap_V")
    d = P.dropna(subset=["i_per_gS"]).assign(lni=lambda x: np.log(x.i_per_gS), ether=lambda x: (x["class"] == "ether (dilute)").astype(int))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("gap_V ~ ether + lni", d, groups=d["paper"]).fit()
    big["dilute_ether_gap_with_current"] = {"n": int(len(d)), "papers": int(d.paper.nunique()), "n_ether": int(d.ether.sum()),
                                            "ether_mV": 1e3 * float(m.params["ether"]), "p_ether": float(m.pvalues["ether"]),
                                            "per_e_fold_of_current_mV": 1e3 * float(m.params["lni"]), "p_current": float(m.pvalues["lni"])}
    out["all_tests_cycles_5_to_50"] = big
    for y in ("midpoint_slowest_V", "vd_slowest_V", "vc_slowest_V", "gap_slowest_V", "gap_zero_current_V"):
        for x in ("synthesis_T_C", "s_frac"):
            d = H[[y, x, "paper"]].dropna()
            if len(d) < 15:
                continue
            r = stats.spearmanr(d[y], d[x])
            out[f"{y}_vs_{x}"] = {"n": int(len(d)), "papers": int(d.paper.nunique()), "spearman": float(r.statistic), "p_spearman": float(r.pvalue),
                                  "mixed": mixed(d, y, x)}
    und = H[H.dopant == "none"]
    out["undoped_only_midpoint_vs_synthesis_T"] = mixed(und, "midpoint_slowest_V", "synthesis_T_C")
    d = H[["midpoint_slowest_V", "synthesis_T_C", "s_frac", "paper"]].dropna()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("midpoint_slowest_V ~ synthesis_T_C + s_frac", d, groups=d["paper"]).fit()
    out["joint_model_T_and_S"] = {"n": int(len(d)), "papers": int(d.paper.nunique()),
                                  "slope_T_mV_per_C": 1e3 * float(m.params["synthesis_T_C"]), "p_T": float(m.pvalues["synthesis_T_C"]),
                                  "slope_S_mV_per_wtpct": 10.0 * float(m.params["s_frac"]), "p_S": float(m.pvalues["s_frac"]),
                                  "spearman_T_vs_S": float(stats.spearmanr(d.synthesis_T_C, d.s_frac).statistic)}
    H = H.assign(SeTe=H.dopant.isin(["Se", "Te"]))
    hh = H[H.dopant.isin(["Se", "Te", "none"])]
    out["Se_Te_vs_undoped"] = {y: two(hh, "SeTe", y) for y in ("midpoint_slowest_V", "gap_slowest_V", "gap_zero_current_V",
                                                                   "R_gap_ohm_cm2", "R_charge_ohm_cm2", "R_discharge_ohm_cm2")}
    for cl in ("carbonate", "ether (dilute)"):
        out[f"{cl}_vs_rest"] = {y: two(H.assign(f=H["class"] == cl), "f", y) for y in ("midpoint_slowest_V", "gap_slowest_V", "gap_zero_current_V")}
    return out, P


# =============================================================================================== E4
def e4_first_cycle(K, meta, T):
    cells = T["cells"].set_index("cell_id")
    txt = (cells.electrolyte_salts + " " + cells.electrolyte_additives + " " + cells.electrolyte_solvents).str.lower()
    grp = defaultdict(dict)
    for k in K:
        if k["cycle"] is None or k["cell"] not in meta.index:
            continue
        key = (k["cell"], k["test"], None if k["i"] is None else round(k["i"], 6), k["basis"])
        grp[key].setdefault(k["cycle"], {})[k["direction"]] = k
    rows = []
    for key, d in grp.items():
        nxt = [c for c in sorted(d) if 2 <= c <= 5]
        if 1 not in d or not nxt:
            continue
        c2, m = nxt[0], meta.loc[key[0]]
        r = {"cell": key[0], "paper": m.paper, "class": m["class"], "dopant": m.dopant, "s_frac": m.s_frac,
             "synthesis_T_C": m.synthesis_T_C, "lino3": ("lino3" in txt.get(key[0], "")) or ("nitrate" in txt.get(key[0], ""))}
        if "discharge" in d[1] and "discharge" in d[c2]:
            a, b = d[1]["discharge"], d[c2]["discharge"]
            r["q1_over_q2"] = float(np.max(a["q"]) / np.max(b["q"]))
            r["discharge_voltage_gain_mV"] = 1e3 * (D.mean_voltage(b["q"], b["V"]) - D.mean_voltage(a["q"], a["V"]))
            g = a["g_s_per_g_basis"]
            r["q1_per_gS"], r["q2_per_gS"] = (float(np.max(a["q"]) / g), float(np.max(b["q"]) / g)) if g else (np.nan, np.nan)
        if "charge" in d[1] and "charge" in d[c2]:
            a, b = d[1]["charge"], d[c2]["charge"]
            r["charge_voltage_gain_mV"] = 1e3 * (D.mean_voltage(b["q"], b["V"]) - D.mean_voltage(a["q"], a["V"]))
        if "charge" in d[1] and "discharge" in d[1]:
            r["first_cycle_charge_over_discharge"] = float(np.max(d[1]["charge"]["q"]) / np.max(d[1]["discharge"]["q"]))
        rows.append(r)
    A = pd.DataFrame(rows).groupby("cell").first().reset_index()
    A["carb"] = known_class_flag(A, "carbonate")
    out = {"cells": int(len(A)), "papers": int(A.paper.nunique()),
           "q1_over_q2_q25_med_q75": q3(A.q1_over_q2), "irreversible_share_of_first_discharge_median": float(1 - 1 / A.q1_over_q2.median()),
           "first_cycle_charge_over_discharge_q25_med_q75": q3(A.first_cycle_charge_over_discharge),
           "discharge_voltage_gain_cycle1_to_2_mV_q25_med_q75": q3(A.discharge_voltage_gain_mV),
           "charge_voltage_gain_cycle1_to_2_mV_q25_med_q75": q3(A.charge_voltage_gain_mV),
           "n_with_both_voltage_changes": int(A[["discharge_voltage_gain_mV", "charge_voltage_gain_mV"]].dropna().shape[0]),
           "first_discharge_mAh_per_gS_q25_med_q75": q3(A.q1_per_gS), "second_discharge_mAh_per_gS_q25_med_q75": q3(A.q2_per_gS),
           "share_first_discharge_above_1675": float((A.q1_per_gS.dropna() > 1675).mean()),
           "carbonate_vs_other": {y: two(A, "carb", y) for y in ("q1_over_q2", "discharge_voltage_gain_mV", "charge_voltage_gain_mV")}}
    e = A[A["class"] == "ether (dilute)"]
    out["dilute_ether_LiNO3"] = {y: two(e, "lino3", y) for y in ("q1_over_q2", "first_cycle_charge_over_discharge", "discharge_voltage_gain_mV")}
    no = A[~A.lino3]
    out["without_LiNO3_carbonate_vs_other"] = {y: two(no, "carb", y) for y in ("q1_over_q2", "discharge_voltage_gain_mV")}
    out["all_cells_LiNO3"] = two(A, "lino3", "q1_over_q2")
    for x in ("s_frac", "synthesis_T_C"):
        out[f"q1_over_q2_vs_{x}"] = mixed(no, "q1_over_q2", x, rank=True)
    return out, A


# =============================================================================================== E5
def e5_predictors(g, GL, T):
    g = g[g.s_loss_100.notna()].copy()
    g["lnspan"] = np.log(g.span.astype(float)); g["lnref"] = np.log(g.ref_cycle.astype(float))
    g["lncurrent"] = np.log(g.i_per_gS.astype(float)); g["lnloading"] = np.log(g.loading_S_mg_cm2.astype(float))
    g["lnareal"] = np.log(g.i_per_gS.astype(float) * g.loading_S_mg_cm2.astype(float) / 1000.0)
    g["lnLi"] = np.log(g.li_thickness_um.astype(float)); g["lnES"] = np.log(g.es_ratio.astype(float))
    g["doped"] = (g.dopant != "none").astype(float); g["SeTe"] = g.dopant.isin(["Se", "Te"]).astype(float)
    g["carbonate"] = (g["class"] == "carbonate").astype(float); g["ether"] = (g["class"] == "ether (dilute)").astype(float)
    g["polymer_solid"] = (g["class"] == "polymer / solid").astype(float)
    g["temperature"] = g.temperature_C.astype(float); g["S_content"] = g.s_frac.astype(float)
    g["synthesis_T"] = g.synthesis_T_C.astype(float); g["year_"] = g.year.astype(float)
    xs = ["lnspan", "lnref", "lncurrent", "lnloading", "lnareal", "S_content", "synthesis_T", "lnLi", "lnES", "temperature",
          "year_", "doped", "SeTe", "carbonate", "ether", "polymer_solid"]
    gs = g.copy()                                   # class predictors of the screen: series without a reported class left out
    for x, cls in (("carbonate", "carbonate"), ("ether", "ether (dilute)"), ("polymer_solid", "polymer / solid")):
        gs[x] = known_class_flag(gs, cls)
    screen = []
    for y in ("s_loss_100", "q_loss_100", "dV_100"):
        for x in xs:
            m = mixed(gs, y, x, rank=True)
            if m:
                d = gs[[y, x]].dropna()
                screen.append({"outcome": y, "predictor": x, **m, "spearman": float(stats.spearmanr(d[y], d[x]).statistic)})
    q = bh([s["p"] for s in screen])
    for s, qi in zip(screen, q):
        s["q_BH"] = float(qi)
    out = {"series": int(len(g)), "papers": int(g.paper.nunique()), "n_tests": len(screen),
           "screen": sorted(screen, key=lambda s: s["p"]),
           "note": "normal scores of outcome and predictor, random intercept per paper; q_BH = Benjamini-Hochberg over all tests"}
    # doped SPAN with the length of the test and the reference cycle as covariates
    d = g.assign(yn=nscore(g.s_loss_100))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("yn ~ doped + lnspan + lnref + polymer_solid", d, groups=d["paper"]).fit()
    out["doped_adjusted"] = {"beta": float(m.params["doped"]), "p": float(m.pvalues["doped"]),
                             "median_loss_doped": float(g[g.doped == 1].s_loss_100.median()), "n_doped": int((g.doped == 1).sum()),
                             "median_loss_undoped": float(g[g.doped == 0].s_loss_100.median()), "n_undoped": int((g.doped == 0).sum()),
                             "polymer_solid_beta": float(m.params["polymer_solid"]), "polymer_solid_p": float(m.pvalues["polymer_solid"])}
    # the modified materials split into Se / Te doping and every other modifier, each against unmodified SPAN
    # (labels: analyze_spandb.dopant_of, rule of 2026-11-28)
    g["group"] = np.where(g.dopant.isin(["Se", "Te"]), "Se_Te", np.where(g.dopant == "other", "other_modifier", "unmodified"))
    mg = {}
    for name, d in g.groupby("group"):
        mg[name] = {"series": int(len(d)), "papers": int(d.paper.nunique()), "s_loss_100_q25_med_q75": q3(d.s_loss_100),
                    "q_loss_100_median": float(d.q_loss_100.median()), "dV_100_median_mV": float(d.dV_100.median()),
                    "span_median": float(d.span.median())}
    for name in ("Se_Te", "other_modifier"):
        d = g[g.group.isin([name, "unmodified"])].copy()
        d["x"] = (d.group == name).astype(float)
        d["yn"] = nscore(d.s_loss_100)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ma = smf.mixedlm("yn ~ x + lnspan + lnref + polymer_solid", d, groups=d["paper"]).fit()
        mg[name]["against_unmodified"] = {"mixed": mixed(d, "s_loss_100", "x", rank=True),
                                          "mixed_adjusted": {"beta": float(ma.params["x"]), "p": float(ma.pvalues["x"])},
                                          "two_groups": two(d, "x", "s_loss_100")}
    d = g.assign(yn=nscore(g.s_loss_100), se=(g.group == "Se_Te").astype(float), ot=(g.group == "other_modifier").astype(float))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mj = smf.mixedlm("yn ~ se + ot", d, groups=d["paper"]).fit()
    mg["joint_model"] = {"beta_Se_Te": float(mj.params["se"]), "p_Se_Te": float(mj.pvalues["se"]),
                         "beta_other_modifier": float(mj.params["ot"]), "p_other_modifier": float(mj.pvalues["ot"])}
    mg["any_modifier_against_unmodified"] = two(g.assign(x=(g.group != "unmodified")), "x", "s_loss_100")
    out["modifier_groups"] = mg
    # within-paper pairs at the same current and reference cycle, compared at their common last cycle
    cells = T["cells"].set_index("cell_id")
    norm = lambda s: re.sub(r"\s+", " ", str(s).strip().lower())        # noqa: E731
    L = {k: v.sort_values("cycle") for k, v in GL.groupby(["cell", "series"])}
    pairs = []
    gu = g.copy()
    for paper, d in gu.groupby("paper"):
        for a, b in itertools.combinations(d.to_dict("records"), 2):
            if a["cell"] == b["cell"] or a["ref_cycle"] != b["ref_cycle"]:
                continue
            ia, ib = [None if (v is None or (isinstance(v, float) and np.isnan(v))) else v for v in (a["i_mA_g"], b["i_mA_g"])]
            if (ia is None) != (ib is None) or (ia is not None and abs(np.log(ia / ib)) > 0.11):
                continue
            ca, cb = cells.loc[a["cell"]], cells.loc[b["cell"]]
            el = lambda c: "|".join(norm(c[k]) for k in ("electrolyte_salts", "electrolyte_solvents", "electrolyte_additives"))   # noqa: E731
            rest = all(norm(ca[k]) == norm(cb[k]) for k in ("separator", "anode", "temperature_C", "cell_format"))
            if not rest:
                continue
            same_el, same_electrode, same_mat = el(ca) == el(cb), ca.electrode_id == cb.electrode_id, a["material"] == b["material"]
            if same_electrode and not same_el:
                kind = "additive" if all(norm(ca[k]) == norm(cb[k]) for k in ("electrolyte_salts", "electrolyte_solvents")) else "electrolyte"
            elif same_el and not same_mat:
                kind = "material"
            else:
                continue
            la, lb = L[(a["cell"], a["series"])], L[(b["cell"], b["series"])]
            h = min(la.cycle.max(), lb.cycle.max())
            if h - a["ref_cycle"] < 20:
                continue
            va = {y: float(np.interp(h, la.cycle, la[y])) for y in ("s", "dV", "q_rel")}
            vb = {y: float(np.interp(h, lb.cycle, lb[y])) for y in ("s", "dV", "q_rel")}
            (x, y_, cx, cy) = (va, vb, a, b) if va["q_rel"] >= vb["q_rel"] else (vb, va, b, a)
            pairs.append({"paper": paper, "kind": kind, "better": cx["cell"], "worse": cy["cell"], "cycle": h,
                          "gap_capacity": x["q_rel"] - y_["q_rel"], "gap_material": x["s"] - y_["s"], "gap_voltage_mV": y_["dV"] - x["dV"],
                          "dopant_better": cx["dopant"], "dopant_worse": cy["dopant"],
                          "series_better": cx["series_id"], "series_worse": cy["series_id"], "test_better": cx["test"], "test_worse": cy["test"],
                          "i_mA_g_better": cx["i_mA_g"], "i_mA_g_worse": cy["i_mA_g"], "basis_better": cx["basis"], "basis_worse": cy["basis"],
                          "ref_cycle": cx["ref_cycle"],
                          "material_better": cx["material"], "material_worse": cy["material"]})
    P = pd.DataFrame(pairs)
    wp = {"pairs": int(len(P)), "papers": int(P.paper.nunique())}
    for kind, d in P.groupby("kind"):
        pp = d.groupby("paper")[["gap_capacity", "gap_material", "gap_voltage_mV"]].median()
        big = d[d.gap_capacity >= 0.05].groupby("paper")[["gap_capacity", "gap_material", "gap_voltage_mV"]].median()
        wp[kind] = {"pairs": int(len(d)), "papers": int(len(pp)), "capacity_gap_median": float(pp.gap_capacity.median()),
                    "material_gap_median": float(pp.gap_material.median()), "voltage_gap_mV_median": float(pp.gap_voltage_mV.median()),
                    "papers_with_gap_5pct": int(len(big)),
                    "share_of_gap_that_is_material_q25_med_q75": q3(big.gap_material / big.gap_capacity),
                    "better_cell_keeps_more_material_in": [int((big.gap_material > 0).sum()), int(len(big))],
                    "better_cell_loses_less_voltage_in": [int((big.gap_voltage_mV > 0).sum()), int(len(big))]}
    m = P[P.kind == "material"]
    dop = m[(m.dopant_better != "none") != (m.dopant_worse != "none")]
    if len(dop):
        sgn = np.where(dop.dopant_better != "none", 1.0, -1.0)
        pp = dop.assign(c=dop.gap_capacity * sgn, s=dop.gap_material * sgn, v=dop.gap_voltage_mV * sgn).groupby("paper")[["c", "s", "v"]].median()
        wp["doped_vs_undoped_same_paper_and_electrolyte"] = {
            "pairs": int(len(dop)), "papers": int(len(pp)), "doped_is_better_in_pairs": int((dop.dopant_better != "none").sum()),
            "capacity_gap_median": float(pp.c.median()), "material_gap_median": float(pp.s.median()), "voltage_gap_mV_median": float(pp.v.median()),
            "papers_doped_keeps_more_material": [int((pp.s > 0).sum()), int(len(pp))],
            "p_sign_material": float(stats.binomtest(int((pp.s > 0).sum()), len(pp)).pvalue),
            "p_sign_voltage": float(stats.binomtest(int((pp.v > 0).sum()), len(pp)).pvalue)}
        mod = pd.Series(np.where(dop.dopant_better != "none", dop.dopant_better, dop.dopant_worse), index=dop.index)
        kind = np.where(mod.isin(["Se", "Te"]), "Se_Te", "other_modifier")
        wp["doped_vs_undoped_same_paper_and_electrolyte"]["papers_by_modifier"] = {
            k: int(dop.paper[kind == k].nunique()) for k in ("Se_Te", "other_modifier")}
    out["within_paper_pairs"] = wp
    return out, P, g


# =============================================================================================== E6
def e6_rate(K, meta, fits):
    grp = defaultdict(lambda: defaultdict(list))
    for k in K:
        if k["type"] == "rate" and k["i"] is not None and k["direction"] == "discharge" and k["cell"] in meta.index:
            grp[(k["cell"], k["test"], k["basis"])][round(k["i"], 6)].append(k)
    long = []
    for (cell, test, basis), d in grp.items():
        if len(d) < 2:
            continue
        m = meta.loc[cell]
        per_step = all(k["cycle"] == 1 for ks in d.values() for k in ks)
        cur = {}
        for i, ks in d.items():
            ks2 = ks if per_step else [k for k in ks if k["cycle"] != 1]
            ks2 = [k for k in ks2 if float(np.min(k["q"])) <= 0.15 * float(np.max(k["q"]))]
            if ks2:
                cur[i] = sorted(ks2, key=lambda k: (k["cycle"] if k["cycle"] is not None else 1e9, k["qc"] != "ok"))[0]
        if len(cur) < 2:
            continue
        ii = sorted(cur)
        ref = cur[ii[0]]
        for i in ii[1:]:
            g = D.register(ref["q"], ref["V"], cur[i]["q"], cur[i]["V"])
            if g is None or g["edge"]:
                continue
            long.append({"cell": cell, "paper": m.paper, "class": m["class"], "ratio": i / ii[0], "s": g["s"], "dV": g["dV_mV"],
                         "rms": g["rms_mV"], "q_rel": float(np.max(cur[i]["q"]) / np.max(ref["q"])), "loading": m.loading_S_mg_cm2})
    RL = pd.DataFrame(long)
    rows = []
    for cell, d in RL.groupby("cell"):
        d = d.sort_values("ratio")
        x = np.concatenate([[0.0], np.log(d.ratio.values)])
        r = {"cell": cell, "paper": d.paper.iloc[0], "class": d["class"].iloc[0], "loading": d.loading.iloc[0], "max_ratio": float(d.ratio.max())}
        for h in (5, 10):
            ok = d.ratio.max() >= h
            r[f"capacity_at_{h}x"] = float(np.interp(np.log(h), x, np.concatenate([[1.0], d.q_rel.values]))) if ok else np.nan
            r[f"stretch_at_{h}x"] = float(np.interp(np.log(h), x, np.concatenate([[1.0], d.s.values]))) if ok else np.nan
            r[f"voltage_loss_at_{h}x_mV"] = float(np.interp(np.log(h), x, np.concatenate([[0.0], d.dV.values]))) if ok else np.nan
        rows.append(r)
    Q = pd.DataFrame(rows).merge(fits[["cell", "described", "good", "rms_mV"]], on="cell", how="left")
    out = {"curves": int(len(RL)), "cells": int(len(Q)), "papers": int(Q.paper.nunique()),
           "registration_misfit_mV_median": float(RL.rms.median()),
           "capacity_at_5x_q25_med_q75": q3(Q.capacity_at_5x), "capacity_at_10x_q25_med_q75": q3(Q.capacity_at_10x),
           "stretch_at_5x_q25_med_q75": q3(Q.stretch_at_5x), "stretch_at_10x_q25_med_q75": q3(Q.stretch_at_10x),
           "voltage_loss_at_5x_mV_q25_med_q75": q3(Q.voltage_loss_at_5x_mV), "voltage_loss_at_10x_mV_q25_med_q75": q3(Q.voltage_loss_at_10x_mV),
           "cells_with_stretch_below_0p9_at_5x": float((Q.stretch_at_5x.dropna() < 0.90).mean()),
           "cells_with_stretch_below_0p8_at_5x": float((Q.stretch_at_5x.dropna() < 0.80).mean())}
    f = Q[Q.rms_mV.notna() & Q.capacity_at_5x.notna()]
    r = stats.spearmanr(f.rms_mV, f.capacity_at_5x)
    out["network_misfit_vs_capacity_at_5x"] = {"cells": int(len(f)), "spearman": float(r.statistic), "p": float(r.pvalue)}
    r = stats.spearmanr(f.rms_mV, f.stretch_at_5x)
    out["network_misfit_vs_stretch_at_5x"] = {"cells": int(len(f)), "spearman": float(r.statistic), "p": float(r.pvalue)}
    f = f.assign(des=f.described.astype(bool))
    out["described_vs_not"] = {y: two(f, "des", y) for y in ("capacity_at_5x", "stretch_at_5x")}
    d = Q[["stretch_at_5x", "loading", "paper"]].dropna()
    d = d.assign(lnload=np.log(d.loading))
    out["stretch_at_5x_vs_ln_loading"] = mixed(d, "stretch_at_5x", "lnload")
    # the simulated model at the same ratios (finite-volume references of the v5 design, Z_CC = 0)
    files = sorted((C.ROOT / "data" / "lispan_geo_refs" / "lispan_geo_design_v5").glob("*.npz"))
    by = defaultdict(dict)
    for fn in files:
        case, rate = fn.stem.rsplit("_", 1)
        by[case][float(rate[:-1])] = np.load(fn, allow_pickle=True)
    sim = []
    for case, d in by.items():
        rr = sorted(d)
        for r_ in rr[1:]:
            g = D.register(d[rr[0]]["Q"], d[rr[0]]["V"], d[r_]["Q"], d[r_]["V"])
            sim.append({"ratio": r_ / rr[0], "s": g["s"], "q_rel": float(d[r_]["Q"].max() / d[rr[0]]["Q"].max())})
    sim = pd.DataFrame(sim)
    out["simulated_model_cells"] = {f"ratio_{int(k)}x": {"n": int(len(d)), "stretch_min_med_max": [float(d.s.min()), float(d.s.median()), float(d.s.max())],
                                                         "capacity_min_med_max": [float(d.q_rel.min()), float(d.q_rel.median()), float(d.q_rel.max())]}
                                    for k, d in sim.groupby("ratio")}
    return out, Q


# =============================================================================================== E7
def e7_caveats(fits, mm, T, meta):
    out = {}
    good = fits[fits.good]
    r = stats.spearmanr(good.ln_k0_1, good.Z_fit_ohm_cm2)
    out["Z_vs_k0_1"] = {"cells_fit_within_25mV": int(len(good)), "spearman": float(r.statistic), "p": float(r.pvalue),
                        "share_Z_below_1_ohm_cm2": {"all_fitted": float((fits.Z_fit_ohm_cm2 < 1).mean()), "within_25mV": float((good.Z_fit_ohm_cm2 < 1).mean()),
                                                    "described": float((fits[fits.described].Z_fit_ohm_cm2 < 1).mean())},
                        "median_ln_k0_1": {"Z_below_1": float(good[good.Z_fit_ohm_cm2 < 1].ln_k0_1.median()),
                                           "Z_above_1": float(good[good.Z_fit_ohm_cm2 >= 1].ln_k0_1.median())}}
    z0 = mm[mm.Z_fit_ohm_cm2 < 1]
    out["Z_vs_k0_1"]["cells_with_Z_below_1_and_charge_branch"] = {"n": int(z0.R_charge_ohm_cm2.notna().sum()),
                                                                  "median_R_charge_ohm_cm2": float(z0.R_charge_ohm_cm2.median())}
    g = mm[mm.good]
    pot = {}
    for y in ("U0_1_mV", "U0_2_mV", "U0_3_mV"):
        for x in ("midpoint_slowest_V", "vd_slowest_V", "gap_slowest_V"):
            d = g[[y, x]].dropna()
            r = stats.spearmanr(d[y], d[x])
            pot[f"{y}_vs_{x}"] = {"n": int(len(d)), "spearman": float(r.statistic), "p": float(r.pvalue)}
    out["fitted_step_potentials_vs_model_free"] = pot
    # reported impedance
    sc = T["scalars"]
    ohm = sc[sc.unit.str.lower().str.contains("ohm|Ω|ω", regex=True)].copy()
    ohm["val"] = ohm.value.map(C.num)
    ohm["cell"] = ohm.cell_id.str.replace(r"_T\d+$", "", regex=True)
    ohm["per_area"] = ohm.unit.str.contains("cm")

    def kind(q):
        q = q.lower()
        if re.search(r"rct|r_ct|charge.transfer|r2\b|rint|interfac|r_sei|rsei|rf\b|r_f|rcei|sei|surface", q):
            return "interface"
        if re.search(r"\brs\b|r_s\b|re\b|r_e\b|rb\b|bulk|ohmic|r1\b|r0|solution|electrolyte", q):
            return "series"
        return "other"
    ohm["kind"] = ohm.quantity.map(kind)
    rows = []
    for cell, d in ohm.groupby("cell"):
        if cell not in meta.index or cell not in set(fits.cell):
            continue
        itf = d[d.kind == "interface"].dropna(subset=["val"])
        if not len(itf):
            continue
        cond = itf.condition.iloc[0]
        dd = d[d.condition == cond]
        tot = dd[dd.kind == "interface"].dropna(subset=["val"]).groupby("quantity").val.first().sum() + dd[dd.kind == "series"].val.dropna().head(1).sum()
        area = meta.loc[cell, "area_cm2"]
        val = tot if bool(dd.per_area.any()) else (tot * area if area and np.isfinite(area) else np.nan)
        rows.append({"cell": cell, "paper": meta.loc[cell, "paper"], "R_EIS_ohm_cm2": val})
    E = pd.DataFrame(rows).dropna().merge(fits[["cell", "Z_cell_ohm_cm2", "good"]], on="cell").dropna()
    if len(E) >= 6:
        r = stats.spearmanr(E.Z_cell_ohm_cm2, E.R_EIS_ohm_cm2)
        out["reported_EIS_vs_fitted_Z"] = {"cells": int(len(E)), "papers": int(E.paper.nunique()), "spearman": float(r.statistic), "p": float(r.pvalue),
                                           "median_EIS": float(E.R_EIS_ohm_cm2.median()), "median_Z_fit": float(E.Z_cell_ohm_cm2.median()),
                                           "cells_with_Z_below_1": int((E.Z_cell_ohm_cm2 < 1).sum()),
                                           "note": "too few cells and no agreement: not a validation either way"}
    return out


# =============================================================================================== E8
def e8_capacity(K, meta):
    best = {}
    for k in K:
        if k["direction"] != "discharge" or k["cell"] not in meta.index or k["basis"] not in ("S", "SPAN"):
            continue
        if k["cycle"] is not None and not (2 <= k["cycle"] <= 20):
            continue
        m = meta.loc[k["cell"]]
        if not m.s_frac or not np.isfinite(m.s_frac) or k["i_per_gS"] is None or k["i_per_gS"] > 400:
            continue
        q_span = float(np.max(k["q"])) * (m.s_frac if k["basis"] == "S" else 1.0)
        if k["cell"] not in best or k["i_per_gS"] < best[k["cell"]]["i"]:
            best[k["cell"]] = {"cell": k["cell"], "paper": m.paper, "dopant": m.dopant, "s_frac": m.s_frac, "q_span": q_span, "i": k["i_per_gS"]}
    B = pd.DataFrame(best.values())
    B = B[(B.q_span > 100) & (B.q_span < 1200) & (B.s_frac > 0.15) & (B.s_frac < 0.75)]
    B["q_S"] = B.q_span / B.s_frac
    out = {"cells": int(len(B)), "papers": int(B.paper.nunique()), "rule": "slowest discharge <= 400 mA/g S, cycles 2-20",
           "capacity_mAh_per_gS_q25_med_q75": q3(B.q_S), "share_of_1675": float(B.q_S.median() / 1675.0),
           "S_content_q25_med_q75": q3(B.s_frac)}
    r = stats.spearmanr(B.q_S, B.s_frac)
    out["capacity_per_gS_vs_S_content"] = {"spearman": float(r.statistic), "p": float(r.pvalue)}
    for name, d in (("all", B), ("undoped", B[B.dopant == "none"])):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = smf.mixedlm("q_span ~ s_frac", d, groups=d["paper"]).fit()
        ci = m.conf_int()
        out[f"line_capacity_per_gSPAN_{name}"] = {"n": int(len(d)), "papers": int(d.paper.nunique()),
                                                  "slope_mAh_per_gS": float(m.params["s_frac"]), "slope_ci95": [float(v) for v in ci.loc["s_frac"]],
                                                  "intercept_mAh_per_gSPAN": float(m.params["Intercept"]), "intercept_ci95": [float(v) for v in ci.loc["Intercept"]]}
    return out, B


# =============================================================================================== E9
def e9_temperature(K_all):
    """Tests that were not run at room temperature (the model assumes it).  Since 2026-11-27 the fits prefer a
    room-temperature rate test (results/lispan/spandb_v5_rt) and the statistics leave out the cells that have none;
    this section records what changed against the earlier run (results/lispan/spandb_v5_final)."""
    import json
    old = json.loads((C.ROOT / "report" / "spandb" / "analysis_v5_final.json").read_text())
    new = json.loads((C.ROOT / "report" / "spandb" / "analysis_v5_rt.json").read_text())
    out = {"curves": {"all": len(K_all), "not_room_temperature": sum(not k["room_T"] for k in K_all),
                      "with_a_stated_temperature": sum(k["T_test"] is not None for k in K_all),
                      "cells_with_cycling_curves_not_at_room_temperature": len({k["cell"] for k in K_all if k["type"] == "cycling" and not k["room_T"]})},
           "fitted_cells": new["n_fitted_all_temperatures"], "without_a_room_temperature_rate_test": new["not_room_temperature"],
           "refitted_with_the_room_temperature_test": ["2022_He_2c01093_C1", "2022_He_2c01093_C2", "2022_He_2c01093_C3"],
           "rule": "stated test temperature outside 15-35 degC (test notes, else a single number in the cell's temperature field)"}

    def pick(d):
        A, B, Cc = d["A_description"], d["B_params_by_class"], d["C_trends"]
        eff = lambda p, c: B["params"][p].get("mixed", {}).get("effects", {}).get(c)        # noqa: E731
        return {"fitted": d["n_fitted"], "described": d["n_described"],
                "described_of_fitted_by_class": {k: [v["described"], v["n"]] for k, v in A["by_class"].items()},
                "odds_described_per_e_fold_loading": A["gee_loading"]["odds_ratio_per_e_fold"],
                "LHCE_odds_ratio": A["gee_class"]["odds_ratio"].get("LHCE"),
                "ether_U0_1_mV": eff("U0_1_mV", "ether (dilute)"), "polymer_solid_U0_1_mV": eff("U0_1_mV", "polymer / solid"),
                "polymer_solid_Z_cell_ohm_cm2": eff("Z_cell_ohm_cm2", "polymer / solid"),
                "U0_2_vs_synthesis_T": {k: Cc["U0_2_vs_synthesis_T"].get(k) for k in ("n", "papers", "slope", "ci95", "p")},
                "pairs_of_described_cells": d["D_within_paper"].get("n_pairs")}
    out["statistics_before"] = pick(old)
    out["statistics_room_temperature_rule"] = pick(new)
    he = {}
    for c in ("C1", "C2", "C3"):
        for name, folder in (("minus10C", "spandb_v5_final"), ("plus22C", "spandb_v5_rt")):
            fn = C.ROOT / "results" / "lispan" / folder / f"2022_He_2c01093_{c}.json"
            if not fn.exists():
                continue
            r = json.loads(fn.read_text())
            f, P = r["fit"], r["fit"]["params"]
            between = [p["rms_mV"] for p in r["predictions"] if "rms_mV" in p and p.get("between")]
            he.setdefault(c, {})[name] = {"rms_mV": f["rms_mV"], "w_S": P["w_S"], "Z_ohm_cm2": 1e4 * P["Z_CC"], "sd_Z": f["sd_total"].get("Z_CC"),
                                          "d_mV": 1e3 * P["d"], "dU0_2_mV": 1e3 * P["dU0_2"], "ln_k0_1": float(np.log(P["k0_1"])),
                                          "blind_between_max_mV": max(between) if between else None,
                                          "flags": sorted({x["flag"] for x in f["flags"] if x.get("level") != "info"})}
    out["He_2022"] = he
    if all(n in he.get(c, {}) for c in ("C1", "C3") for n in ("minus10C", "plus22C")):
        for name in ("minus10C", "plus22C"):
            a, b = he["C1"][name], he["C3"][name]
            out[f"He_2022_LHCE_minus_carbonate_{name}"] = {"dZ_ohm_cm2": a["Z_ohm_cm2"] - b["Z_ohm_cm2"], "sd": float(np.hypot(a["sd_Z"], b["sd_Z"])),
                                                          "dU0_2_mV": (a["dU0_2_mV"] + a["d_mV"]) - (b["dU0_2_mV"] + b["d_mV"])}
    return out


def e10_all_temperatures(K_all, meta, T, fits):
    """The main model-free results again with EVERY test, whatever its temperature (the sections above use the tests
    at room temperature only)."""
    out = {}
    fade, g, GL = e1_fade(K_all, meta)
    sp = fade["split_of_capacity_loss"]
    out["capacity_fade"] = {"series": fade["series"], "papers": fade["papers"], "series_with_10pct_loss": sp["series_with_10pct_loss"],
                            "share_active_material_q25_med_q75": sp["share_active_material_q25_med_q75"]}
    ch, H, _, mm = e2_charge(K_all, meta, fits)
    c10 = ch["cycling"]["after_cycle_10"]
    out["charge_curves"] = {"cycles_with_20mV_change": c10["cycles_with_20mV_change"], "share_polarization_like": c10["share_polarization_like"],
                            "gap_zero_current_V_q25_med_q75": ch["rate_tests"]["gap_zero_current_V_q25_med_q75"],
                            "Z_vs_R_charge_described": ch["fitted_resistance_vs_charge_branch"].get("described")}
    mid, _ = e3_midpoint(H, K_all, meta)
    out["midpoint_vs_s_frac"] = mid["all_tests_cycles_5_to_50"]["midpoint_V_vs_s_frac"]["mixed"]
    fc, _ = e4_first_cycle(K_all, meta, T)
    out["first_cycle"] = {"cells": fc["cells"], "q1_over_q2_q25_med_q75": fc["q1_over_q2_q25_med_q75"], "LiNO3": fc["dilute_ether_LiNO3"]["q1_over_q2"]}
    pr, _, _ = e5_predictors(g, GL, T)
    out["doped"] = {**pr["doped_adjusted"], "screen": next(x for x in pr["screen"] if x["outcome"] == "s_loss_100" and x["predictor"] == "doped"),
                    "same_paper": pr["within_paper_pairs"].get("doped_vs_undoped_same_paper_and_electrolyte")}
    return out


# =============================================================================================== figures
def figures(RES, g, GL, H, Qch, mm, A, P, Qrate, B, Pmid):
    C.FIG.mkdir(exist_ok=True)
    # charge branch
    f, ax = plt.subplots(1, 3, figsize=(14, 4.4))
    ax[0].axhline(0, color=C.DGRY, lw=0.8); ax[0].axvline(0, color=C.DGRY, lw=0.8)
    ax[0].plot([-150, 500], [-150, 500], color=C.GRY, lw=1.3)
    ax[0].plot(Qch.d_dis.clip(-150, 500), Qch.d_chg.clip(-150, 500), "o", ms=4, color=C.MAR, alpha=0.5, mew=0)
    c = RES["charge_curves"]["cycling"]["after_cycle_10"]
    ax[0].set_xlabel("discharge voltage lost since the reference cycle [mV]"); ax[0].set_ylabel("charge voltage gained [mV]")
    ax[0].set_title(f"cycling: {c['later_cycles']} cycles, {c['papers']} papers\nopposite moves in {100 * c['share_polarization_like']:.0f} % of changes ≥ 20 mV", fontsize=10.5, loc="left")
    d = mm[mm.good][["Z_cell_ohm_cm2", "R_charge_ohm_cm2", "described"]].dropna()
    lim = [3, 1500]
    ax[1].plot(lim, lim, color=C.GRY, lw=1.3)
    for des, col, lab in ((False, C.GRY, "fit within 25 mV"), (True, C.MAR, "described")):
        dd = d[d.described == des]
        ax[1].plot(dd.Z_cell_ohm_cm2.clip(lim[0], lim[1]), dd.R_charge_ohm_cm2.clip(lim[0], lim[1]), "o", ms=6, color=col, alpha=0.8, mew=0, label=lab)
    ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].legend(fontsize=9, loc="upper left")
    v = RES["charge_curves"]["fitted_resistance_vs_charge_branch"]
    ax[1].set_xlabel("resistance from the network fit (discharge only) [Ω cm²]"); ax[1].set_ylabel("resistance from the charge curves [Ω cm²]")
    ax[1].set_title(f"rank correlation {v['fit_within_25mV']['spearman_Z_vs_R_charge']:.2f} (fits ≤ 25 mV), {v['described']['spearman_Z_vs_R_charge']:.2f} (described)", fontsize=10.5, loc="left")
    ax[2].hist(H.gap_slowest_V.dropna(), bins=np.arange(0.1, 1.0, 0.05), color=C.GRY, label="slowest current")
    ax[2].hist(H.gap_zero_current_V.dropna(), bins=np.arange(0.1, 1.0, 0.05), color=C.MAR, alpha=0.85, label="extrapolated to zero current")
    ax[2].set_xlabel("gap between charge and discharge [V]"); ax[2].set_ylabel("cells"); ax[2].legend(fontsize=9)
    ax[2].set_title(f"median gap at zero current {H.gap_zero_current_V.median():.2f} V", fontsize=10.5, loc="left")
    f.tight_layout(); f.savefig(C.FIG / "exp_charge_branch.png", dpi=160); plt.close(f)
    # midpoint (larger sample: every test with both branches at a cycle between 5 and 50)
    f, ax = plt.subplots(1, 2, figsize=(9.8, 4.2))
    big = RES["midpoint_potential"]["all_tests_cycles_5_to_50"]
    for a, x, lab, unit, sc in ((ax[0], "s_frac", "sulfur content of SPAN [weight fraction]", "mV per wt %", 0.01),
                                (ax[1], "synthesis_T_C", "synthesis temperature [°C]", "mV per °C", 1.0)):
        d = Pmid[[x, "midpoint_V", "dopant"]].dropna()
        for dop, col in (("none", C.DGRY), ("other", C.GRY), ("Se", C.MAR), ("Te", C.MAR)):
            dd = d[d.dopant == dop]
            a.plot(dd[x], dd.midpoint_V, "o", ms=4.5, color=col, alpha=0.65, mew=0)
        r = big[f"midpoint_V_vs_{x}"]
        xx = np.array([d[x].quantile(0.02), d[x].quantile(0.98)])
        a.plot(xx, d.midpoint_V.median() + r["mixed"]["slope"] / 1e3 * (xx - d[x].median()), color="k", lw=1.6)
        a.set_xlabel(lab); a.set_ylim(1.75, 2.15)
        a.set_title(f"{r['mixed']['n']} cells, {r['mixed']['papers']} papers: {sc * r['mixed']['slope']:+.2f} {unit}, p = {r['mixed']['p']:.3f}", fontsize=10, loc="left")
    ax[0].set_ylabel("midpoint of charge and discharge [V]")
    f.tight_layout(); f.savefig(C.FIG / "exp_midpoint.png", dpi=160); plt.close(f)
    # first cycle
    f, ax = plt.subplots(1, 2, figsize=(9.8, 4.2))
    bins = np.arange(0.9, 2.6, 0.08)
    ax[0].hist(A[~A.lino3].q1_over_q2.dropna().clip(0.9, 2.5), bins=bins, color=C.GRY, label=f"no LiNO₃ ({int((~A.lino3).sum())} cells)")
    ax[0].hist(A[A.lino3].q1_over_q2.dropna().clip(0.9, 2.5), bins=bins, color=C.MAR, alpha=0.85, label=f"with LiNO₃ ({int(A.lino3.sum())} cells)")
    ax[0].set_xlabel("first discharge capacity / second"); ax[0].set_ylabel("cells"); ax[0].legend(fontsize=9)
    d = A[["discharge_voltage_gain_mV", "charge_voltage_gain_mV"]].dropna()
    ax[1].hist(d.discharge_voltage_gain_mV.clip(-100, 500), bins=np.arange(-100, 520, 20), color=C.MAR, alpha=0.85, label="discharge")
    ax[1].hist(d.charge_voltage_gain_mV.clip(-100, 500), bins=np.arange(-100, 520, 20), color=C.GRY, alpha=0.9, label="charge")
    ax[1].set_xlabel("mean voltage of cycle 2 minus cycle 1 [mV]"); ax[1].legend(fontsize=9)
    ax[1].set_title(f"{len(d)} cells with both branches", fontsize=10.5, loc="left")
    f.tight_layout(); f.savefig(C.FIG / "exp_first_cycle.png", dpi=160); plt.close(f)
    # fade: split and pairs
    f, ax = plt.subplots(1, 2, figsize=(10.4, 4.3))
    last = GL[GL.dn > 0].sort_values("cycle").groupby(["cell", "series"]).last().reset_index()
    a = last[last.q_rel <= 0.90]
    ax[0].plot([0, 0.9], [0, 0.9], color=C.GRY, lw=1.3)
    ax[0].plot((1 - a.q_rel).clip(0, 0.9), (1 - a.s).clip(-0.1, 0.9), "o", ms=5, color=C.MAR, alpha=0.6, mew=0)
    ax[0].set_xlabel("capacity lost at the last cycle"); ax[0].set_ylabel("active material lost (model-free)")
    sp = RES["capacity_fade"]["split_of_capacity_loss"]
    ax[0].set_title(f"{sp['series_with_10pct_loss']} series: median share from lost material {sp['share_active_material_q25_med_q75'][1]:.2f}", fontsize=10.5, loc="left")
    kinds = [k for k in ("electrolyte", "additive", "material") if k in RES["fade_predictors"]["within_paper_pairs"]]
    w = RES["fade_predictors"]["within_paper_pairs"]
    xk = np.arange(len(kinds))
    ax[1].bar(xk - 0.2, [100 * w[k]["capacity_gap_median"] for k in kinds], 0.4, color=C.GRY, label="capacity")
    ax[1].bar(xk + 0.2, [100 * w[k]["material_gap_median"] for k in kinds], 0.4, color=C.MAR, label="active material")
    ax[1].set_xticks(xk, [f"{k}\n({w[k]['papers']} papers)" for k in kinds]); ax[1].legend(fontsize=9)
    ax[1].set_ylabel("better minus worse cell, last common cycle [points]")
    ax[1].set_title("same paper, one thing changed", fontsize=10.5, loc="left")
    f.tight_layout(); f.savefig(C.FIG / "exp_fade.png", dpi=160); plt.close(f)
    # rate capability
    f, ax = plt.subplots(1, 2, figsize=(9.6, 4.2))
    ax[0].hist(Qrate.capacity_at_5x.dropna().clip(0.2, 1.2), bins=np.arange(0.2, 1.25, 0.05), color=C.GRY, label="capacity")
    ax[0].hist(Qrate.stretch_at_5x.dropna().clip(0.2, 1.2), bins=np.arange(0.2, 1.25, 0.05), color=C.MAR, alpha=0.7, label="stretch of the curve")
    ax[0].set_xlabel("at 5 × the slowest current, relative to the slowest"); ax[0].set_ylabel("cells"); ax[0].legend(fontsize=9)
    d = Qrate[["capacity_at_5x", "rms_mV"]].dropna()
    ax[1].plot(d.capacity_at_5x, d.rms_mV.clip(0, 120), "o", ms=5, color=C.DGRY, alpha=0.7, mew=0)
    ax[1].axhline(25, color="k", lw=1, ls="--")
    ax[1].set_xlabel("capacity at 5 × the slowest current"); ax[1].set_ylabel("misfit of the network fit [mV]")
    r = RES["rate_tests_model_free"]["network_misfit_vs_capacity_at_5x"]
    ax[1].set_title(f"rank correlation {r['spearman']:+.2f} ({r['cells']} cells)", fontsize=10.5, loc="left")
    f.tight_layout(); f.savefig(C.FIG / "exp_rate.png", dpi=160); plt.close(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spandb", default=None)
    a = ap.parse_args()
    sp = C.spandb_path(a.spandb)
    T = C.tables(sp)
    meta = C.cell_meta(sp, T)
    K_all = C.curves(sp, T)
    K = [k for k in K_all if k["room_T"]]                 # tests at room temperature (or with no stated temperature)
    fits = pd.read_csv(C.ROOT / "report" / "spandb" / "analysis_v5_rt.csv")
    fits = fits[fits.room_temperature & (fits.anode_reference == "Li")].copy()   # room-temperature rate test, lithium reference
    li_in = set(meta[meta.anode_reference != "Li"].cell)
    RES = {"date": "2026-11-27", "temperature_rule": "tests at room temperature only (15-35 degC, or no stated temperature)",
           "anode_rule": "cells with a Li-In alloy anode are left out of every analysis of potentials (midpoint, branch voltages) "
                         "and of the fitted cells; analyses of changes within a cell (fade, gap, resistance slopes) keep them",
           "data": {"curves_with_points_all_temperatures": len(K_all), "curves_with_points": len(K),
                    "cells_with_li_in_anode": len(li_in), "cells_with_li_in_anode_and_curves": len(li_in & {k["cell"] for k in K}),
                    "discharge": sum(k["direction"] == "discharge" for k in K),
                    "charge": sum(k["direction"] == "charge" for k in K), "cells": int(len(meta)), "fitted_cells": int(len(fits))}}
    RES["capacity_fade"], g, GL = e1_fade(K, meta)
    RES["charge_curves"], H, Qch, mm = e2_charge(K, meta, fits)
    RES["charge_curves"]["same_electrode_pairs_fit_vs_model_free"] = e2_pairs(K, meta, fits, sp)
    RES["midpoint_potential"], Pmid = e3_midpoint(H, K, meta)
    RES["first_cycle"], A = e4_first_cycle(K, meta, T)
    RES["fade_predictors"], P, g2 = e5_predictors(g, GL, T)
    RES["rate_tests_model_free"], Qrate = e6_rate(K, meta, fits)
    RES["caveats_of_fitted_parameters"] = e7_caveats(fits, mm, T, meta)
    RES["reversible_capacity"], B = e8_capacity(K, meta)
    RES["test_temperature"] = e9_temperature(K_all)
    RES["all_temperatures"] = e10_all_temperatures(K_all, meta, T, fits)
    (HERE / "tables").mkdir(exist_ok=True)
    H.to_csv(HERE / "tables" / "rate_test_branches.csv", index=False)
    A.to_csv(HERE / "tables" / "first_cycle.csv", index=False)
    P.to_csv(HERE / "tables" / "cycling_pairs_within_paper.csv", index=False)
    Qrate.to_csv(HERE / "tables" / "rate_capability.csv", index=False)
    Pmid.to_csv(HERE / "tables" / "midpoint_all_tests.csv", index=False)
    Qch.to_csv(HERE / "tables" / "cycling_branch_changes.csv", index=False)
    g2[["cell", "paper", "class", "dopant", "span", "ref_cycle", "s_loss_100", "q_loss_100", "dV_100"]].to_csv(HERE / "tables" / "cycling_model_free_series.csv", index=False)
    last = GL[GL.dn > 0].sort_values("cycle").groupby(["cell", "series"]).last().reset_index()
    last[["cell", "paper", "class", "cycle", "ref_cycle", "s", "dV", "q_rel", "x_delta", "rms"]].to_csv(HERE / "tables" / "cycling_last_cycle.csv", index=False)
    figures(RES, g, GL, H, Qch, mm, A, P, Qrate, B, Pmid)
    C.jdump(RES, HERE / "explore_spandb.json")
    print("written", HERE / "explore_spandb.json")


if __name__ == "__main__":
    main()
