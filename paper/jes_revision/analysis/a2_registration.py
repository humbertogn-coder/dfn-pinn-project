"""JES revision, analysis 2: audit of the reference-curve registration (report/explore/datasets.register).

(1) selection funnel of the cycling series, (2) capacity balance with all terms, (3) practical identifiability of the
capacity scale s for every accepted later cycle (profile of the misfit on a fixed support, signal of a 5 % change of s,
blocked cross-validation against the one-parameter baselines), (4) sensitivity of the headline numbers to the settings
of the registration (overlap rule, window, fixed support, reference cycle, stated ambient temperature, quality flags,
identifiability screen).  Nothing here changes the stored results; it writes paper/jes_revision/results/a2_*.json/csv.
"""
from __future__ import annotations

import math
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "report" / "explore"))
sys.path.insert(0, str(ROOT / "report" / "spandb"))
sys.path.insert(0, str(ROOT / "scripts"))
import common as C  # noqa: E402
import datasets as D  # noqa: E402

OUT = ROOT / "paper" / "jes_revision" / "results"
SP = Path(os.environ["SPANDB"])
REGISTER0 = D.register


def q3(x):
    x = np.asarray(pd.Series(x).dropna(), float)
    return [float(v) for v in np.percentile(x, [25, 50, 75])] if len(x) else [float("nan")] * 3


def make_register(lo=0.05, hi=0.90, n=80, min_cover=0.70, fixed_support=False, s_bounds=(0.25, 1.8)):
    """Variant of datasets.register.  fixed_support: the misfit of every trial s is evaluated on the same points (those
    that stay inside the reference for all s within +-15 % of the first estimate)."""
    def reg(q_ref, v_ref, q, v):
        g0 = REGISTER0(q_ref, v_ref, q, v, lo=lo, hi=hi, n=n, s_bounds=s_bounds) if min_cover == 0.70 and not fixed_support else None
        q_ref_, v_ref_, q_, v_ = (np.asarray(a, float) for a in (q_ref, v_ref, q, v))
        o = np.argsort(q_ref_); q_ref_, v_ref_ = q_ref_[o], v_ref_[o]
        o = np.argsort(q_); q_, v_ = q_[o], v_[o]
        if g0 is not None:
            return g0
        qe, qre, qr0 = q_[-1], q_ref_[-1], q_ref_[0]
        x = np.linspace(max(lo * qe, q_[0]), hi * qe, n)
        y = np.interp(x, q_, v_)
        mask_fixed = None

        def cost(s):
            xr = x / s
            ok = (xr >= qr0) & (xr <= qre)
            if mask_fixed is not None:
                if not ok[mask_fixed].all():
                    return np.inf, np.nan, 0.0
                ok = mask_fixed
            if ok.sum() < min_cover * n:
                return np.inf, np.nan, 0.0
            r = np.interp(xr[ok], q_ref_, v_ref_) - y[ok]
            d = float(np.mean(r))
            return float(np.sqrt(np.mean((r - d) ** 2))), d, float(ok.mean())

        def search(lo_s, hi_s, m=241):
            grid = np.exp(np.linspace(math.log(lo_s), math.log(hi_s), m))
            c = np.array([cost(s)[0] for s in grid])
            if not np.isfinite(c).any():
                return None
            j = int(np.nanargmin(np.where(np.isfinite(c), c, np.nan)))
            a, b = grid[max(j - 1, 0)], grid[min(j + 1, len(grid) - 1)]
            for _ in range(40):
                m1, m2 = b - 0.618 * (b - a), a + 0.618 * (b - a)
                if cost(m1)[0] <= cost(m2)[0]:
                    b = m2
                else:
                    a = m1
            s = 0.5 * (a + b)
            if not np.isfinite(cost(s)[0]):
                s = grid[j]
            return s
        s = search(*s_bounds)
        if s is None:
            return None
        if fixed_support:
            lo_s, hi_s = s / 1.15, s * 1.15
            mask_fixed = (x / hi_s >= qr0) & (x / lo_s <= qre)
            if mask_fixed.sum() < 0.5 * n:
                return None
            s2 = search(lo_s, hi_s, 121)
            if s2 is None:
                return None
            s = s2
        rms, d, cov = cost(s)
        if not np.isfinite(rms):
            return None
        v_end = float(v_[-1])
        below = np.nonzero(v_ref_ <= v_end + d)[0]
        x_delta = float(q_ref_[below[0]] / qre) if len(below) else 1.0
        return {"s": float(s), "dV_mV": 1e3 * d, "rms_mV": 1e3 * rms, "cover": cov, "x_delta": x_delta,
                "edge": bool(s <= s_bounds[0] * 1.02 or s >= s_bounds[1] * 0.98)}
    return reg


# ---------------------------------------------------------------------------------------------- headline numbers
def label_mod(d):
    return d != "none"


def headline(G, GL):
    g = G[G.usable].copy()
    gl = GL[GL.dn > 0]
    out = {"series": int(len(g)), "cells": int(g.cell.nunique()), "publications": int(g.paper.nunique()),
           "later_cycles": int(len(gl)), "median_rms_mV": float(gl.rms.median()) if len(gl) else float("nan")}
    last = gl.sort_values("cycle").groupby("series_id").last().reset_index().sort_values(["cell", "series"], kind="stable")
    a = last[last.q_rel <= 0.90].copy()
    a["F_obs"] = 1 - a.q_rel
    a["F_scale"] = 1 - a.s
    a["F_cut"] = a.s * (1 - a.x_delta)
    a["r_bal"] = a.F_obs - a.F_scale - a.F_cut
    a["share"] = a.F_scale / a.F_obs
    out["fade10"] = {"series": int(len(a)), "publications": int(a.paper.nunique()), "share_scale_q": q3(a.share),
                     "share_cut_q": q3(a.F_cut / a.F_obs), "share_rest_q": q3(a.r_bal / a.F_obs),
                     "share_ci_pub_boot": C.cluster_boot(a, lambda d: d.share.median(), n=2000) if len(a) > 5 else None}
    gt = g[g.s_loss_100.notna()].copy()
    gt["mod"] = gt.dopant.map(label_mod)
    gt["carb"] = gt["class"] == "carbonate"
    out["trend"] = {"series": int(len(gt)), "publications": int(gt.paper.nunique())}
    for flag, name in (("mod", "modified"), ("carb", "carbonate")):
        gg = gt if flag == "mod" else gt[gt["class"] != "not reported"]      # class contrast: known classes only
        A, B = gg[gg[flag]], gg[~gg[flag]]
        pa, pb = A.groupby("paper").s_loss_100.median(), B.groupby("paper").s_loss_100.median()
        p = float(stats.mannwhitneyu(pa, pb, alternative="two-sided").pvalue) if len(pa) > 2 and len(pb) > 2 else float("nan")
        out["trend"][name] = {"n": [int(len(A)), int(len(B))], "publications": [int(len(pa)), int(len(pb))],
                              "median": [float(A.s_loss_100.median()), float(B.s_loss_100.median())], "p_publication_medians": p}
    return out, a


def run_variant(K, meta, reg=None, ref_min_cycle=10, attempts=None):
    D.register = reg or REGISTER0
    try:
        G, GL = D.registered_series(K, meta, ref_min_cycle=ref_min_cycle, attempts=attempts)
    finally:
        D.register = REGISTER0
    return G, GL


# ---------------------------------------------------------------------------------------------- funnel
def funnel(K, meta):
    grp = defaultdict(dict)
    for k in K:
        if k["type"] != "cycling" or k["direction"] != "discharge" or k["cycle"] is None:
            continue
        key = (k["cell"], k["test"], None if k["i"] is None else round(k["i"], 6), k["basis"])
        grp[key][k["cycle"]] = k
    n_all = len(grp)
    two = {k: d for k, d in grp.items() if len(d) >= 2}
    known_i = {k: d for k, d in two.items() if k[2] is not None}
    with_ref = {k: d for k, d in two.items() if len([c for c in d if c >= 10]) >= 2}
    out = {"groups_cell_test_current": n_all, "with_two_or_more_cycles": len(two),
           "of_these_with_known_current": len(known_i),
           "with_reference_at_cycle_10_or_later_and_a_later_cycle": len(with_ref),
           "cells_in_meta": int(sum(k[0] in meta.index for k in with_ref))}
    attempts = []
    G, GL = run_variant(K, meta, attempts=attempts)
    out["series_built"] = int(len(G)); out["usable"] = int(G.usable.sum())
    out["series_removed_by_capacity_filter"] = out["cells_in_meta"] - out["series_built"]
    out["later_cycles_attempted"] = int((G.n_good - 1).clip(lower=0).sum() + G.n_bad.sum())
    out["later_cycles_rejected"] = int(G.n_bad.sum()); out["later_cycles_accepted"] = int((GL.dn > 0).sum())
    out["series_without_accepted_later_cycle"] = int((~G.usable).sum())
    out["usable_with_span_20"] = int((G.usable & G.s_loss_100.notna()).sum())
    out["usable_reference_cycle_q"] = q3(G[G.usable].ref_cycle); out["usable_span_q"] = q3(G[G.usable].span)
    # reasons of rejection, counted in the same pass as the results (one reason per later cycle, in this order of
    # precedence: no overlap, s at a bound, misfit); a series removed by the capacity filter has no attempted cycle
    reasons = {"accepted": out["later_cycles_accepted"], "no_overlap_70pct": int(G.n_no_overlap.sum()),
               "s_at_bound": int(G.n_edge.sum()), "rms_above_25mV": int(G.n_rms.sum())}
    A = pd.DataFrame(attempts)
    assert len(A) == out["later_cycles_attempted"] == sum(reasons.values()), (len(A), out["later_cycles_attempted"], reasons)
    assert reasons["no_overlap_70pct"] + reasons["s_at_bound"] + reasons["rms_above_25mV"] == out["later_cycles_rejected"]
    assert not A.duplicated(["series_id", "cycle"]).any()
    A.to_csv(OUT / "a2_registration_attempts.csv", index=False)
    out["rejection_reasons_later_cycles"] = reasons
    return out, G, GL


# ---------------------------------------------------------------------------------------------- identifiability
def identifiability(K, meta, G, GL):
    grp = defaultdict(dict)
    for k in K:
        if k["type"] != "cycling" or k["direction"] != "discharge" or k["cycle"] is None:
            continue
        key = D.series_id(k["cell"], k["test"], None if k["i"] is None else round(k["i"], 6), k["basis"])
        cur = grp[key].get(k["cycle"])
        if cur is None or (cur["qc"] != "ok" and k["qc"] == "ok"):
            grp[key][k["cycle"]] = k
    rows = []
    gl = GL[GL.dn > 0]
    for r in gl.itertuples():
        d = grp.get(r.series_id)
        if d is None or r.ref_cycle not in d or r.cycle not in d:
            continue
        kr, kc = d[r.ref_cycle], d[r.cycle]
        qr, vr = np.asarray(kr["q"], float), np.asarray(kr["V"], float)
        o = np.argsort(qr); qr, vr = qr[o], vr[o]
        q, v = np.asarray(kc["q"], float), np.asarray(kc["V"], float)
        o = np.argsort(q); q, v = q[o], v[o]
        qe = q[-1]
        x = np.linspace(max(0.05 * qe, q[0]), 0.90 * qe, 80)
        y = np.interp(x, q, v)
        s0 = r.s
        sg = s0 * np.exp(np.linspace(-0.15, 0.15, 61))
        mask = (x / sg.max() >= qr[0]) & (x / sg.min() <= qr[-1])
        if mask.sum() < 30:
            rows.append({"cell": r.cell, "series": r.series, "series_id": r.series_id, "cycle": r.cycle, "paper": r.paper,
                         "fixed_support_points": int(mask.sum())})
            continue
        prof = []
        for s in sg:
            rr = np.interp(x[mask] / s, qr, vr) - y[mask]
            prof.append(np.sqrt(np.mean((rr - rr.mean()) ** 2)))
        prof = np.array(prof) * 1e3
        j = int(np.argmin(prof))
        rmin = prof[j]
        rec = {"cell": r.cell, "series": r.series, "series_id": r.series_id, "cycle": r.cycle, "paper": r.paper, "s": s0, "dV": r.dV, "rms": r.rms,
               "fixed_support_points": int(mask.sum()), "s_fixed": float(sg[j]), "rms_fixed": float(rmin),
               "min_at_edge_of_profile": bool(j in (0, len(sg) - 1))}
        for sig in (3.0, 5.0, 10.0):       # s values whose misfit is within the stated voltage noise of the best one
            ok = prof <= math.sqrt(rmin ** 2 + sig ** 2)
            rec[f"s_lo_{int(sig)}"] = float(sg[ok].min()); rec[f"s_hi_{int(sig)}"] = float(sg[ok].max())
            rec[f"open_{int(sig)}"] = bool(ok[0] or ok[-1])
        # signal of a 5 % change of s that a shift cannot absorb (mV rms), from the reference curve itself
        xr = x[mask] / s0
        dv = np.gradient(np.interp(xr, qr, vr), xr)
        col = -xr * dv                       # dV / d ln s
        rec["signal_5pct_mV"] = float(1e3 * 0.05 * np.std(col))
        rec["slope_mean_mV_per_10pct"] = float(-1e3 * 0.1 * np.mean(dv) * qr[-1])
        J = np.column_stack([0.05 * col * 1e3, -20.0 * np.ones_like(col)])   # columns scaled to 5 % in s and 20 mV in delta
        sv = np.linalg.svd(J, compute_uv=False)
        rec["cond_scaled"] = float(sv[0] / sv[-1]) if sv[-1] > 0 else float("inf")
        # blocked cross-validation (4 contiguous capacity blocks) of three models on the fixed support
        xm, ym = x[mask], y[mask]
        blocks = np.array_split(np.arange(len(xm)), 4)
        err = {"both": [], "shift": [], "scale": []}
        for b in blocks:
            tr = np.setdiff1d(np.arange(len(xm)), b)

            def fit(model):
                if model == "shift":
                    dd = np.mean(np.interp(xm[tr], qr, vr) - ym[tr]); return 1.0, dd
                best = (np.inf, 1.0, 0.0)
                for s in sg:
                    rr = np.interp(xm[tr] / s, qr, vr) - ym[tr]
                    dd = rr.mean() if model == "both" else 0.0
                    c = np.sqrt(np.mean((rr - dd) ** 2))
                    if c < best[0]:
                        best = (c, s, dd)
                return best[1], best[2]
            for model in err:
                s_, d_ = fit(model)
                if model == "shift" and not ((xm[b] >= qr[0]) & (xm[b] <= qr[-1])).all():
                    err[model].append(np.nan); continue
                rr = np.interp(xm[b] / s_, qr, vr) - d_ - ym[b]
                err[model].append(np.sqrt(np.mean(rr ** 2)) * 1e3)
        for model in err:
            rec[f"cv_{model}"] = float(np.nanmean(err[model]))
        rows.append(rec)
    I = pd.DataFrame(rows)
    I.to_csv(OUT / "a2_identifiability.csv", index=False)
    J = I.dropna(subset=["s_fixed"])
    out = {"later_cycles": int(len(I)), "with_fixed_support": int(len(J)),
           "s_fixed_minus_s_q": q3(J.s_fixed - J.s), "abs_diff_p95": float((J.s_fixed - J.s).abs().quantile(0.95)),
           "minimum_at_edge_of_profile": int(J.min_at_edge_of_profile.sum()),
           "signal_5pct_mV_q": q3(J.signal_5pct_mV), "signal_below_2mV": int((J.signal_5pct_mV < 2).sum()),
           "signal_below_5mV": int((J.signal_5pct_mV < 5).sum()), "cond_scaled_q": q3(J.cond_scaled)}
    for sig in (3, 5, 10):
        w = J[f"s_hi_{sig}"] - J[f"s_lo_{sig}"]
        out[f"interval_width_noise_{sig}mV_q"] = q3(w)
        out[f"interval_open_noise_{sig}mV"] = int(J[f"open_{sig}"].sum())
        out[f"interval_half_width_above_0.05_noise_{sig}mV"] = int((w / 2 > 0.05).sum())
    out["cv_rms_mV_q"] = {m: q3(J[f"cv_{m}"]) for m in ("both", "shift", "scale")}
    out["cv_both_better_than_shift"] = float((J.cv_both < J.cv_shift).mean())
    out["cv_both_better_than_scale"] = float((J.cv_both < J.cv_scale).mean())
    out["cv_n"] = int(J.cv_both.notna().sum())
    return out, I


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    T = C.tables(SP)
    meta = C.cell_meta(SP, T)
    K_all = C.curves(SP, T)
    K = [k for k in K_all if k["room_T"]]
    res = {}
    res["funnel"], G, GL = funnel(K, meta)
    base, a = headline(G, GL)
    res["base"] = base
    # all terms of the capacity balance on the same series
    res["balance"] = {"series": int(len(a)), "F_obs_q": q3(a.F_obs), "F_scale_q": q3(a.F_scale), "F_cut_q": q3(a.F_cut),
                      "r_bal_q": q3(a.r_bal), "share_above_1": int((a.share > 1).sum()), "share_below_0": int((a.share < 0).sum()),
                      "share_above_0.5": int((a.share > 0.5).sum()), "cut_share_above_0.5": int((a.F_cut / a.F_obs > 0.5).sum()),
                      "no_crossing_x_equal_1": int((a.x_delta >= 1.0).sum()), "abs_r_bal_above_0.05": int((a.r_bal.abs() > 0.05).sum()),
                      "delta_negative": int((a.dV < 0).sum()), "s_above_1": int((a.s > 1).sum()),
                      "sum_ratio_scale": float(a.F_scale.sum() / a.F_obs.sum()), "sum_ratio_cut": float(a.F_cut.sum() / a.F_obs.sum())}
    known = a[a.i_mA_g.notna()]
    pub = a.groupby("paper").share.median()
    res["balance"]["aggregations_of_the_share"] = {
        "all_series": {"aggregation": "median over series", "series": int(len(a)), "publications": int(a.paper.nunique()),
                       "median": float(a.share.median())},
        "series_with_recorded_current": {"aggregation": "median over series", "series": int(len(known)),
                                         "publications": int(known.paper.nunique()), "median": float(known.share.median())},
        "publication_weighted": {"aggregation": "median of the publication medians", "publications": int(len(pub)), "median": float(pub.median())},
        "ratio_of_sums": {"aggregation": "sum of F_scale / sum of F_obs", "series": int(len(a)), "value": float(a.F_scale.sum() / a.F_obs.sum())}}
    gl = GL[GL.dn > 0]
    res["balance"]["all_later_cycles"] = {"n": int(len(gl)), "no_crossing": int((gl.x_delta >= 1.0).sum()),
                                          "r_bal_q": q3(gl.q_rel - gl.s * gl.x_delta), "s_above_1": int((gl.s > 1).sum()),
                                          "delta_negative": int((gl.dV < 0).sum())}
    a.to_csv(OUT / "a2_balance_series.csv", index=False)
    res["identifiability"], I = identifiability(K, meta, G, GL)
    # sensitivity of the headline numbers
    var = {}
    for name, kw in (("overlap_0.80", dict(min_cover=0.80)), ("overlap_0.90", dict(min_cover=0.90)),
                     ("window_5_80", dict(lo=0.05, hi=0.80)), ("window_10_85", dict(lo=0.10, hi=0.85)),
                     ("window_5_95", dict(lo=0.05, hi=0.95)), ("fixed_support", dict(fixed_support=True))):
        Gv, GLv = run_variant(K, meta, make_register(**kw))
        var[name] = headline(Gv, GLv)[0]
        print(name, var[name]["series"], var[name]["fade10"]["share_scale_q"], var[name]["trend"]["modified"], flush=True)
    for rc in (5, 20):
        Gv, GLv = run_variant(K, meta, None, ref_min_cycle=rc)
        var[f"reference_cycle_{rc}"] = headline(Gv, GLv)[0]
    Ks = [k for k in K_all if k["T_test"] is not None and 15 <= k["T_test"] <= 35]
    Gv, GLv = run_variant(Ks, meta)
    var["stated_ambient_only"] = headline(Gv, GLv)[0]
    Kq = [k for k in K if k["qc"] == "ok"]
    Gv, GLv = run_variant(Kq, meta)
    var["curves_without_quality_flag"] = headline(Gv, GLv)[0]
    # identifiability screen: later cycles whose 5 % signal is at least 5 mV and whose 5 mV interval is closed
    good = I[(I.signal_5pct_mV >= 5) & (~I.open_5.fillna(True).astype(bool))][["series_id", "cycle"]]
    GLs = GL.merge(good.assign(keep=1), on=["series_id", "cycle"], how="left", validate="one_to_one")
    GLs = GLs[(GLs.dn == 0) | (GLs.keep == 1)]
    keep_series = set(GLs[GLs.dn > 0].series_id)
    var["identifiability_screen_later_cycles"] = {"later_cycles_kept": int((GLs.dn > 0).sum()), "series_kept": len(keep_series)}
    lastS = GLs[GLs.dn > 0].sort_values("cycle").groupby("series_id").last().reset_index().sort_values(["cell", "series"], kind="stable")
    aS = lastS[lastS.q_rel <= 0.90]
    var["identifiability_screen_later_cycles"]["fade10"] = {"series": int(len(aS)), "publications": int(aS.paper.nunique()),
                                                            "share_scale_q": q3((1 - aS.s) / (1 - aS.q_rel))}
    res["sensitivity"] = var
    C.jdump(res, OUT / "a2_registration.json")
    print("written")


if __name__ == "__main__":
    main()
