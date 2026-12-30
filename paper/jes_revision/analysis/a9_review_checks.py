#!/usr/bin/env python
"""JES revision, analysis 9: checks added after the internal review of 2026-12-29.

    python paper/jes_revision/analysis/a9_review_checks.py

Nothing is fitted here.  The script reads the stored rate fits (with their points), the tables of report/explore/ and
the results of a1-a3, and writes
    results/a9_review_checks.json        summary numbers
    results/a9_cell_checks.csv           one row per eligible cell: how its curves and geometry were chosen, end capacities
    results/a9_prediction_baseline.csv   one row per scored prediction: model against interpolation between the fitted curves

Parts
  1 deviations   cells in which the choice of curves or of the geometry departs from the plain rule (pooled tests, fitted
                 curves from different tests, geometry set to a limit, a fitted curve labeled cycle 1, mass basis unknown,
                 separator that is not a polyolefin, data beyond the time window) and the counts without them;
                 `fit_repeated` separates the repeated fits in which the loading of the model cell changes with u
  2 capacity     end capacity of the two fitted curves, measured and computed by the finite-volume solver
  3 baseline     error of the predictions against a linear interpolation (or extrapolation) in the current between the
                 two fitted curves at equal capacity, on the same points (inside both fitted curves and inside the time
                 window of the surrogate; `time_window` counts the points that the window removes)
  4 rate_share   share of the capacity lost with the current that the capacity scale accounts for, (1 - s) / (1 - q)
  5 modifier     contrast of the capacity-scale loss by length of the test, with the interaction
  6 balance      capacity balance with the other order of the two terms
  7 class_U1     difference of U1 between dilute ether and carbonate with errors clustered by publication
  8 resistance   fitted resistance of the cells that carry the flag of the lower bound
  9 recovery_test  the stored recovery test with simulated cells (public package of simulated tests) read in two more
                 ways: fixed-geometry surrogate without the thinnest cathode, loading-only fits in the cells whose f
                 differs from the assumed one
Part 1 also holds the loading trend at low transport load and without the solver check, and the scale factor per gram
of sulfur of the cells that meet all criteria.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "paper" / "jes_revision" / "results"
RUN = ROOT / "results" / "lispan" / "spandb_v5_rt"
FRAC = 0.90                      # the fitted points end at this fraction of the end capacity (scripts/lispan_spandb_fit.py)


def q3(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return [float(v) for v in np.percentile(x, [25, 50, 75])] if len(x) else None


def nscore(x):
    r = stats.rankdata(x)
    return stats.norm.ppf((r - 0.5) / len(r))


def cluster_median_ci(values, groups, n=4000, seed=0):
    rng = np.random.default_rng(seed)
    by = {}
    for v, g in zip(values, groups):
        by.setdefault(g, []).append(v)
    keys = sorted(by)
    bs = [np.median(np.concatenate([by[k] for k in rng.choice(keys, len(keys))])) for _ in range(n)]
    return [float(v) for v in np.percentile(bs, [2.5, 97.5])]


def odds_ratio(df, y, x="ll"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        g = smf.gee(f"{y} ~ {x}", "paper", df, family=sm.families.Binomial(), cov_struct=sm.cov_struct.Independence()).fit()
    ci = np.exp(g.conf_int().loc[x])
    return {"cells": int(len(df)), "publications": int(df.paper.nunique()), "odds_ratio_per_efold": float(np.exp(g.params[x])),
            "ci95": [float(ci[0]), float(ci[1])], "p": float(g.pvalues[x])}


def test_of(curve_id):
    return curve_id.rsplit("_K", 1)[0]


def cells_and_predictions():
    R = pd.read_csv(OUT / "a1_rate_cells.csv")
    rows, preds = [], []
    for c in R.cell:
        d = json.loads((RUN / f"{c}.json").read_text(encoding="utf-8"))
        g, f = d["geometry"], d["fit"]
        notes = set(d.get("curve_notes", [])) | set(d.get("basis_notes", []))
        flags = {x["flag"] for x in f["flags"]}
        c1, c2 = d["curves"]
        fv = d.get("fv_check", {}).get("curves", [])
        scored = [p for p in d.get("predictions", []) if "rms_mV" in p]
        rows.append({
            "cell": c, "pooled_tests": bool(d.get("mixed_tests")),
            "fitted_curves_from_different_tests": len({test_of(k) for k in d["calibration_curves"]}) > 1,
            "geometry_set_to_a_limit": "geometry_clipped" in g.get("notes", []),
            "fitted_curve_labeled_cycle_1": any(x == 1 for x in d.get("calibration_cycles", [])),
            "current_basis_note": "; ".join(sorted(n for n in notes if n.startswith("current "))),
            "mass_basis_unknown": "basis_unknown" in notes,
            "separator_not_polyolefin": "separator_not_polyolefin" in g.get("notes", []),
            "data_beyond_time_window": "beyond_window" in flags,
            "geometry_refitted_with_u": int(g.get("iterations", 1)) > 1,
            # the repeated fit changes the model cell only when the loading on the capacity basis is known (m_eq = u x loading);
            # with an assumed loading the geometry is the same and the repeat only restarts the search
            "loading_source": g["loading_source"],
            "loading_rescaled_with_u": int(g.get("iterations", 1)) > 1 and g["loading_source"].startswith("w_S"),
            "thickness_reported_um": g["reported"].get("thickness_um"), "thickness_used_um": g["L_cat_um"], "f_used": g["f"],
            "Z_ohm_cm2": 1e4 * f["params"]["Z_CC"], "flag_resistance_at_lower_bound": "Z_CC_zero" in flags,
            "currents_in_test": int(d["n_currents"]), "held_out_currents": int(d["n_currents"]) - 2, "scored_predictions": len(scored),
            "i_slow_A_g": c1["i_sp"], "i_fast_A_g": c2["i_sp"],
            "q_end_measured_slow": c1["q"][-1] / FRAC, "q_end_measured_fast": c2["q"][-1] / FRAC,
            "q_end_solver_slow": fv[0].get("Q_end_fv") if len(fv) == 2 else np.nan,
            "q_end_solver_fast": fv[1].get("Q_end_fv") if len(fv) == 2 else np.nan})
        q1, v1, q2, v2 = (np.asarray(x, float) for x in (c1["q"], c1["V"], c2["q"], c2["V"]))
        i1, i2 = c1["i_sp"], c2["i_sp"]
        for p in scored:
            q, vd, vm, i = np.asarray(p["q"], float), np.asarray(p["V_data"], float), np.asarray(p["V"], float), p["i_sp"]
            # time window of the surrogate: the fitting script scores the leading points with t / t_end <= 1 and stores their
            # share as `coverage` (time grows with capacity, so these are the first points); the stored error is reproduced
            inside = np.arange(len(q)) < int(round(p["coverage"] * len(q)))
            assert abs(1e3 * float(np.sqrt(np.mean((vm[inside] - vd[inside]) ** 2))) - p["rms_mV"]) < 1e-6 * max(1.0, p["rms_mV"]), (c, i)
            common = (q >= max(q1[0], q2[0])) & (q <= min(q1[-1], q2[-1])) & np.isfinite(vm)
            ok = common & inside
            if ok.sum() < 10:
                continue
            a, b = np.interp(q[ok], q1, v1), np.interp(q[ok], q2, v2)
            w, wl = (i - i1) / (i2 - i1), (np.log(i) - np.log(i1)) / (np.log(i2) - np.log(i1))
            rm = lambda v: 1e3 * float(np.sqrt(np.mean((v - vd[ok]) ** 2)))   # noqa: E731
            preds.append({"cell": c, "current_A_g": i, "kind": "interpolation" if p.get("between") else "extrapolation",
                          "share_of_points_compared": float(ok.mean()), "points_compared": int(ok.sum()),
                          "share_of_points_in_time_window": float(inside.mean()),
                          "points_beyond_time_window_left_out": int((common & ~inside).sum()), "rmse_model_all_points_mV": p["rms_mV"],
                          "rmse_model_mV": rm(vm[ok]), "rmse_linear_in_current_mV": rm(a + w * (b - a)),
                          "rmse_linear_in_log_current_mV": rm(a + wl * (b - a))})
    C = pd.DataFrame(rows).merge(R[["cell", "paper", "good", "described", "n_between", "between_max", "loading_S_mg_cm2", "w_S", "fv_net", "theta_max"]], on="cell")
    U = pd.read_csv(ROOT / "report/spandb/analysis_v5_rt.csv")[["cell", "util_S"]]
    C = C.merge(U, on="cell", how="left")
    return C, pd.DataFrame(preds)


def deviations(C):
    cats = ["pooled_tests", "fitted_curves_from_different_tests", "geometry_set_to_a_limit", "fitted_curve_labeled_cycle_1",
            "mass_basis_unknown", "separator_not_polyolefin", "data_beyond_time_window", "geometry_refitted_with_u"]
    interp = C.described & (C.n_between > 0)
    out = {"categories": {k: {"cells": int(C[k].sum()), "calibration_compatible": int((C[k] & C.good).sum()),
                               "all_criteria": int((C[k] & C.described).sum()), "interpolation_tested": int((C[k] & interp).sum())} for k in cats}}
    rf = C[C.geometry_refitted_with_u]
    out["fit_repeated"] = {"cells": int(len(rf)), "loading_rescaled_with_u": int(rf.loading_rescaled_with_u.sum()),
                           "loading_assumed_same_geometry": int((~rf.loading_rescaled_with_u).sum()),
                           "by_loading_source": {str(k): int(v) for k, v in rf.loading_source.value_counts().items()},
                           "without_reported_sulfur_loading": int(rf.loading_S_mg_cm2.isna().sum()),
                           "note": "the fit is repeated when |ln(u fitted / u initial)| > 0.05; the model cell changes only when the "
                                   "loading on the capacity basis is known"}
    th = C.thickness_reported_um.notna()
    out["thickness"] = {"reported": int(th.sum()), "kept": int((th & (np.abs(C.thickness_used_um - C.thickness_reported_um) < 0.5)).sum()),
                        "recalculated": int((th & (np.abs(C.thickness_used_um - C.thickness_reported_um) >= 0.5)).sum()),
                        "accepted_cells_that_keep_it": int((th & C.described & (np.abs(C.thickness_used_um - C.thickness_reported_um) < 0.5)).sum())}
    any_dev = C.pooled_tests | C.geometry_set_to_a_limit | C.fitted_curve_labeled_cycle_1
    keep = C[~any_dev].copy()

    def counts(d):
        return {"eligible": int(len(d)), "calibration_compatible": int(d.good.sum()), "all_criteria": int(d.described.sum()),
                "interpolation_tested": int((d.described & (d.n_between > 0)).sum()), "calibration_only": int((d.described & (d.n_between == 0)).sum())}

    def trend(d):
        L = d[d.loading_S_mg_cm2.notna()].copy()
        L["y"] = L.described.astype(float)
        L["ll"] = np.log(L.loading_S_mg_cm2)
        return odds_ratio(L, "y")

    out["all_cells"] = {**counts(C), "loading_trend": trend(C)}
    out["without_pooled_limit_or_cycle1"] = {"cells_left_out": int(any_dev.sum()), "accepted_left_out": int((any_dev & C.described).sum()),
                                             **counts(keep), "loading_trend": trend(keep)}
    out["held_out_currents"] = {"total": int(C.held_out_currents.sum()), "scored": int(C.scored_predictions.sum()),
                                "not_scored": int((C.held_out_currents - C.scored_predictions).sum())}
    # the loading trend and the accuracy of the surrogate: highest loading group (quartiles of a1), cells at low transport
    # load, and the outcome without the solver check (criteria i, iii and iv)
    L = C[C.loading_S_mg_cm2.notna()].copy()
    top = L[L.loading_S_mg_cm2 > L.loading_S_mg_cm2.quantile(.75)]
    low = C[C.theta_max <= 0.006].copy()
    alt = C.copy()
    alt["described"] = alt.good & (alt.w_S <= 1.6) & ~(alt.between_max > 25)
    out["loading_and_surrogate_accuracy"] = {
        "highest_loading_group": {"cells": int(len(top)), "fail_solver_check": int((top.fv_net > 5).sum()),
                                  "with_interpolated_prediction": int((top.n_between > 0).sum()),
                                  "of_these_all_criteria": int((top.described & (top.n_between > 0)).sum())},
        "trend_theta_le_0.006": trend(low), "trend_without_solver_check": trend(alt)}
    acc = C[C.described & C.util_S.notna()]
    out["scale_factor_per_gram_sulfur"] = {"cells_meeting_all_criteria_with_value": int(len(acc)), "above_1.6": int((acc.util_S > 1.6).sum()),
                                           "largest": float(acc.util_S.max()),
                                           "note": "the bound u <= 1.6 is applied on the mass basis of the source"}
    return out


def capacity(C):
    d = C[C.q_end_solver_slow.notna() & C.q_end_solver_fast.notna()].copy()
    d["loss_measured"] = 1 - d.q_end_measured_fast / d.q_end_measured_slow
    d["loss_solver"] = 1 - d.q_end_solver_fast / d.q_end_solver_slow
    out = {"note": "end capacities of the two fitted curves; measured = last fitted point / 0.90; the solver stops at 1.0 V, "
                   "the cut-off voltages of the experiments differ"}
    for name, s in (("all_criteria", d[d.described]), ("eligible", d)):
        big = s[s.loss_measured > 0.05]
        out[name] = {"cells": int(len(s)), "median_loss_measured": float(s.loss_measured.median()), "median_loss_solver": float(s.loss_solver.median()),
                     "cells_losing_more_than_5pct": int(len(big)), "median_share_explained": float((big.loss_solver / big.loss_measured).median()),
                     "solver_over_measured_slow_q": q3(s.q_end_solver_slow / s.q_end_measured_slow),
                     "solver_over_measured_fast_q": q3(s.q_end_solver_fast / s.q_end_measured_fast)}
    return out


def baseline(P, C):
    acc, good = set(C.cell[C.described]), set(C.cell[C.good])
    out = {"note": "same points for the three predictors: capacities inside both fitted curves and inside the time window of the surrogate",
           "time_window": {"scored_predictions": int(len(P)), "points_compared": int(P.points_compared.sum()),
                           "predictions_with_points_beyond_the_window": int((P.share_of_points_in_time_window < 1).sum()),
                           "points_beyond_the_window_left_out": int(P.points_beyond_time_window_left_out.sum())}}
    for kind in ("interpolation", "extrapolation"):
        for name, d in (("all", P[P.kind == kind]), ("cells_meeting_all_criteria", P[(P.kind == kind) & P.cell.isin(acc)])):
            if not len(d):
                continue
            out[f"{kind}_{name}"] = {
                "predictions": int(len(d)), "cells": int(d.cell.nunique()), "median_share_of_points": float(d.share_of_points_compared.median()),
                "median_model_mV": float(d.rmse_model_mV.median()), "median_linear_mV": float(d.rmse_linear_in_current_mV.median()),
                "median_log_mV": float(d.rmse_linear_in_log_current_mV.median()),
                "model_within_25mV": float((d.rmse_model_mV <= 25).mean()), "linear_within_25mV": float((d.rmse_linear_in_current_mV <= 25).mean()),
                "model_better_than_linear": int((d.rmse_model_mV < d.rmse_linear_in_current_mV).sum()),
                "model_better_than_log": int((d.rmse_model_mV < d.rmse_linear_in_log_current_mV).sum())}
    I = P[(P.kind == "interpolation") & P.cell.isin(good)]
    g = I.groupby("cell")
    out["calibration_compatible_cells_with_interpolation"] = {
        "cells": int(g.ngroups), "all_within_25mV_model": int((g.rmse_model_mV.max() <= 25).sum()),
        "all_within_25mV_linear": int((g.rmse_linear_in_current_mV.max() <= 25).sum())}
    E = P[(P.kind == "extrapolation") & P.cell.isin(acc)]
    out["extrapolation_cells_meeting_all_criteria"]["cells_above_25mV_at_least_once"] = int((E.groupby("cell").rmse_model_all_points_mV.max() > 25).sum())
    return out


def rate_share():
    R = pd.read_csv(ROOT / "report" / "explore" / "tables" / "rate_capability.csv")
    out = {"cells_in_table": int(len(R)), "publications_in_table": int(R.paper.nunique()),
           "note": "registration of each rate curve on the slowest curve of its test; no limit on the misfit"}
    for tag in ("5x", "10x"):
        d = R[R[f"capacity_at_{tag}"].notna() & R[f"stretch_at_{tag}"].notna()]
        q, s = d[f"capacity_at_{tag}"].to_numpy(), d[f"stretch_at_{tag}"].to_numpy()
        o = {"cells": int(len(d)), "publications": int(d.paper.nunique()), "median_relative_capacity": float(np.median(q)),
             "median_capacity_scale": float(np.median(s)), "scale_below_0.90": int((s < 0.90).sum()), "largest_scale": float(s.max())}
        for thr in (0.10, 0.23):
            m = (1 - q) >= thr
            sh = (1 - s[m]) / (1 - q[m])
            o[f"loss_at_least_{int(100 * thr)}pct"] = {"cells": int(m.sum()), "median_share_of_scale": float(np.median(sh)),
                                                        "ci95_publications": cluster_median_ci(sh, d.paper.to_numpy()[m])}
        out[tag] = o
    B = pd.read_csv(OUT / "a2_balance_series.csv")
    out["cycling_reference"] = {"series": int(len(B)), "median_share_of_scale": float(B.share.median()),
                                "series_with_loss_at_least_23pct": int((B.F_obs >= 0.23).sum()),
                                "median_share_of_scale_loss_at_least_23pct": float(B[B.F_obs >= 0.23].share.median())}
    L = pd.read_csv(ROOT / "report" / "explore" / "tables" / "cycling_last_cycle.csv")
    out["cycling_reference"]["pearson_scale_vs_relative_capacity"] = {"series": int(len(L)), "r": float(np.corrcoef(L.s, L.q_rel)[0, 1])}
    return out


def modifier():
    S = pd.read_csv(OUT / "a3_series.csv")
    A = pd.read_csv(OUT / "a2_registration_attempts.csv")
    S["md"] = S["modified"].astype(float)
    S["later_cycles"] = S.series_id.map(A[A.outcome == "accepted"].groupby("series_id").size()).fillna(0).astype(int)

    def mixed(d, formula, term):
        d = d.copy()
        d["yn"] = nscore(d["y"])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = smf.mixedlm(formula, d, groups=d["paper"]).fit(reml=True)
        return float(m.pvalues[term])

    def row(d, y="s_loss_100"):
        d = d.assign(y=d[y])
        return {"series": int(len(d)), "modified": int(d.md.sum()), "median_comparison": float(d[d.md == 0][y].median()),
                "median_modified": float(d[d.md == 1][y].median()), "p_mixed_normal_scores": mixed(d, "yn ~ md", "md")}

    out = {"all": row(S), "shorter_than_100_cycles": row(S[S.span < 100]), "100_cycles_or_more": row(S[S.span >= 100]),
           "current_reported": row(S[S.i_mA_g.notna()]), "current_not_reported": row(S[S.i_mA_g.isna()]),
           "three_or_more_later_cycles": row(S[S.later_cycles >= 3]), "measured_capacity_all": row(S, "q_loss_100"),
           "series_with_one_later_cycle": int((S.later_cycles == 1).sum()), "series_with_two_later_cycles": int((S.later_cycles == 2).sum())}
    d = S.assign(y=S.s_loss_100, ls=np.log(S.span))
    out["interaction_with_log_length_p"] = mixed(d, "yn ~ md * ls", "md:ls")
    out["modifier_with_log_length_as_covariate_p"] = mixed(d, "yn ~ md + ls", "md")
    out["series_of_exactly_400_cycles"] = int((S.span == 400).sum())
    return out


def balance():
    B = pd.read_csv(OUT / "a2_balance_series.csv")
    return {"series": int(len(B)), "share_scale_first_q": q3(B.share), "share_cut_scale_first_q": q3(B.F_cut / B.F_obs),
            "share_scale_cut_first_q": q3(B.x_delta * (1 - B.s) / B.F_obs), "share_cut_cut_first_q": q3((1 - B.x_delta) / B.F_obs),
            "note": "1 - s x = (1 - s) + s (1 - x) (article) or (1 - x) + x (1 - s) (other order)"}


def class_u1(C):
    A = pd.read_csv(ROOT / "report" / "spandb" / "analysis_v5_rt.csv")
    d = A[A.cell.isin(set(C.cell[C.described])) & A["class"].isin(["carbonate", "ether (dilute)", "LHCE", "other liquid"])].copy()
    d["eth"], d["lh"], d["ot"] = ((d["class"] == k).astype(float) for k in ("ether (dilute)", "LHCE", "other liquid"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("U0_1_mV ~ eth + lh + ot", d, groups=d["paper"]).fit(reml=True)
        o = smf.ols("U0_1_mV ~ eth + lh + ot", d).fit(cov_type="cluster", cov_kwds={"groups": d["paper"]})
    return {"cells": int(len(d)), "publications": int(d.paper.nunique()),
            "random_intercept": {"difference_mV": float(m.params["eth"]), "ci95": [float(v) for v in m.conf_int().loc["eth"]], "p": float(m.pvalues["eth"]),
                                 "sd_between_publications_mV": float(np.sqrt(m.cov_re.iloc[0, 0]))},
            "clustered_by_publication": {"difference_mV": float(o.params["eth"]), "ci95": [float(v) for v in o.conf_int().loc["eth"]], "p": float(o.pvalues["eth"])}}


def resistance(C):
    f = C[C.flag_resistance_at_lower_bound]
    return {"cells_with_flag": int(len(f)), "below_1_ohm_cm2": int((f.Z_ohm_cm2 < 1).sum()), "from_1_to_40_ohm_cm2": int((f.Z_ohm_cm2 >= 1).sum()),
            "largest_ohm_cm2": float(f.Z_ohm_cm2.max()), "meeting_all_criteria": int(f.described.sum()),
            "note": "the flag is set when Z lies within 2 % of its range (0-2000 Ohm cm2) from the lower bound, that is below 40 Ohm cm2"}


def recovery_test():
    """Two readings of the stored recovery test with simulated cells (Table S10; public package of simulated tests)."""
    src = ROOT / "results/lispan/geometry/known_truth_v5_0.2+2.json"
    if not src.exists():
        return {"note": "stored fits of the simulated test not found"}
    d = json.loads(src.read_text(encoding="utf-8"))
    thin = min(d["geometries"], key=lambda g: d["geometries"][g][0])
    e4 = {n: [] for n in ("U1", "U2", "U3")}
    zl, same = [], 0
    for r in d["results"]:
        ft = r["fits"].get("v4", {})
        if r["geometry"] != thin and "err" in ft:
            e = ft["err"]
            for n, v in zip(("U1", "U2", "U3"), (e["d"], e["d"] + e["dU0_2"], e["d"] + e["dU0_2"] + e["dU0_3rel2"])):
                e4[n].append(v)
        fl = r["fits"].get("v5_load", {})
        if fl.get("same_as"):
            same += 1
        elif "err" in fl:
            zl.append(fl["err"]["Z_CC"])
    return {"fixed_geometry_surrogate_without_thinnest_cathode": {
                "cathode_left_out_um": float(d["geometries"][thin][0]), "cells": len(e4["U1"]),
                **{f"rms_{n}_mV": float(np.sqrt(np.mean(np.array(v) ** 2))) for n, v in e4.items()}},
            "loading_only": {"cells_where_the_assumed_f_is_true": same, "other_cells": len(zl),
                             "rms_Z_over_true_Z_in_the_other_cells": float(np.sqrt(np.mean(np.array(zl) ** 2)) / (1e4 * d["args"]["Z"]))}}


def main():
    C, P = cells_and_predictions()
    res = {"deviations": deviations(C), "capacity": capacity(C), "baseline": baseline(P, C), "rate_share": rate_share(), "modifier": modifier(),
           "balance": balance(), "class_U1": class_u1(C), "resistance": resistance(C), "recovery_test": recovery_test()}
    C.drop(columns=["good", "described", "n_between", "between_max", "loading_S_mg_cm2", "w_S"]).to_csv(OUT / "a9_cell_checks.csv", index=False)
    P.to_csv(OUT / "a9_prediction_baseline.csv", index=False)
    (OUT / "a9_review_checks.json").write_text(json.dumps(res, indent=1), encoding="utf-8", newline="\n")
    print(json.dumps({k: res[k] for k in ("deviations", "capacity")}, indent=1)[:2500])
    return 0


if __name__ == "__main__":
    sys.exit(main())
