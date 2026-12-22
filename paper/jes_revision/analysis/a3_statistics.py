"""JES revision, analysis 3: statistics that the revision plan asks to recompute or to add.

- material label with an explicit "not reported" class (audit item C10);
- modified against unmodified SPAN: one primary publication-aware test, secondary tests, overlap of publications,
  common cycle horizon, strata of test length (C09, C17);
- matched pairs inside publications, with their aggregation (C11); every member of a pair carries the three-class
  label of its material, so the contrast can be restricted to controls that are stated to be unmodified;
- electrolyte classes with interval of the difference; series without a reported electrolyte are left out of the class
  contrasts (they are kept in a sensitivity entry "..._including_unknown_class");
- sulfur content and midpoint potential with group-mean centring (within- and between-publication slopes);
- first cycle restricted to curves reported per mass of sulfur (C16);
- signed table of the electrolyte pairs of the rate fits (C08).

Writes paper/jes_revision/results/a3_statistics.json and tables.
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "report" / "explore"))
sys.path.insert(0, str(ROOT / "report" / "spandb"))
sys.path.insert(0, str(ROOT / "scripts"))
import common as C  # noqa: E402
import datasets as D  # noqa: E402
import analyze_spandb as A  # noqa: E402

OUT = ROOT / "paper" / "jes_revision" / "results"
SP = Path(os.environ["SPANDB"])
EXP = json.load(open(ROOT / "report" / "explore" / "explore_spandb.json", encoding="utf-8"))

_EXPLICIT = re.compile(r"^(none|no\b|0(\.0+)?\s*(wt|at|mol)?\s*%)|no added|undoped|pristine|control", re.I)


def label3(m):
    """Se / Te / other / unmodified (stated) / not reported.  The two last classes are both 'none' in analyze_spandb."""
    lab = A.dopant_of(m)
    if lab != "none":
        return lab
    raw = (m.get("dopants") or "").strip()
    return "unmodified_stated" if _EXPLICIT.search(raw) else "not_reported"


def nscore(x):
    r = stats.rankdata(x)
    return stats.norm.ppf((r - 0.5) / len(r))


def q3(x):
    x = pd.Series(x).dropna()
    return [float(x.quantile(.25)), float(x.median()), float(x.quantile(.75))] if len(x) else [np.nan] * 3


def mixed_flag(df, y, flag, covs=()):
    d = df[[y, flag, "paper", *covs]].dropna().copy()
    d["yn"] = nscore(d[y])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("yn ~ " + " + ".join([flag, *covs]), d, groups=d["paper"]).fit(reml=True)
    ci = m.conf_int().loc[flag]
    return {"n": int(len(d)), "publications": int(d.paper.nunique()), "beta": float(m.params[flag]), "ci95": [float(ci[0]), float(ci[1])],
            "p": float(m.pvalues[flag])}


def compare(df, flag, y, n_boot=4000, n_perm=10000):
    d = df[[flag, y, "paper"]].dropna().copy()
    d[flag] = d[flag].astype(bool)
    a, b = d[d[flag]], d[~d[flag]]
    pa, pb = a.groupby("paper")[y].median(), b.groupby("paper")[y].median()
    diff = lambda x: x[x[flag]][y].median() - x[~x[flag]][y].median()  # noqa: E731
    out = {"n": [int(len(a)), int(len(b))], "publications": [int(len(pa)), int(len(pb))],
           "publications_total": int(d.paper.nunique()), "publications_in_both_groups": int(len(set(pa.index) & set(pb.index))),
           "median": [float(a[y].median()), float(b[y].median())], "iqr": [q3(a[y]), q3(b[y])],
           "difference_of_medians": float(diff(d)), "difference_ci95_publication_bootstrap": C.cluster_boot(d, diff, n=n_boot),
           "p_mann_whitney_series": float(stats.mannwhitneyu(a[y], b[y], alternative="two-sided").pvalue),
           "p_mann_whitney_publication_medians": float(stats.mannwhitneyu(pa, pb, alternative="two-sided").pvalue),
           "p_permutation_between_publications": C.cluster_perm(d, diff, flag, n=n_perm),
           "mixed_normal_scores": mixed_flag(d.assign(f=d[flag].astype(float)), y, "f")}
    return out


def fade(T, meta, K):
    mats = T["materials"].set_index("material_id").to_dict("index")
    lab = {mid: label3(m) for mid, m in mats.items()}
    counts = pd.Series(lab).value_counts().to_dict()
    G, GL = D.registered_series(K, meta, ref_min_cycle=10)
    g = G[G.usable & G.s_loss_100.notna()].copy()
    g["label3"] = g.material.map(lab).fillna("not_reported")
    g["modified"] = g.label3.isin(["Se", "Te", "other"])
    g["lnspan"] = np.log(g.span.astype(float)); g["lnref"] = np.log(g.ref_cycle.astype(float))
    g["polymer_solid"] = (g["class"] == "polymer / solid").astype(float)
    g["carb"] = g["class"] == "carbonate"
    out = {"materials_by_label": counts, "series": int(len(g)), "publications": int(g.paper.nunique()),
           "series_by_label": g.label3.value_counts().to_dict(),
           "publications_by_label": g.groupby("label3").paper.nunique().to_dict(),
           "median_by_label": g.groupby("label3").s_loss_100.median().to_dict(),
           "median_span_by_group": {"modified": float(g[g.modified].span.median()), "unmodified_or_not_reported": float(g[~g.modified].span.median())}}
    out["modified_vs_rest"] = compare(g, "modified", "s_loss_100")
    out["modified_vs_rest"]["mixed_adjusted_span_ref_polymer"] = mixed_flag(g.assign(f=g.modified.astype(float)), "s_loss_100", "f",
                                                                             ("lnspan", "lnref", "polymer_solid"))
    known = g[g.label3 != "not_reported"]
    out["modified_vs_stated_unmodified"] = compare(known, "modified", "s_loss_100")
    nr = g[~g.modified].assign(nrflag=lambda d: d.label3 == "not_reported")
    out["not_reported_vs_stated_unmodified"] = compare(nr, "nrflag", "s_loss_100", n_boot=2000, n_perm=4000)
    for y, nm in (("q_loss_100", "capacity_loss"), ("dV_100", "voltage_translation")):
        out["modified_vs_rest_" + nm] = compare(g, "modified", y, n_boot=2000, n_perm=4000)
    # subgroups
    for nm, flag in (("Se_Te", g.label3.isin(["Se", "Te"])), ("other_modifier", g.label3 == "other")):
        d = g[flag | ~g.modified].assign(f=lambda x: x.label3.isin(["Se", "Te"]) if nm == "Se_Te" else x.label3 == "other")
        out[nm + "_vs_rest_unmodified"] = compare(d, "f", "s_loss_100", n_boot=2000, n_perm=4000)
    both = g[g.modified].assign(f=lambda x: x.label3.isin(["Se", "Te"]))
    out["Se_Te_vs_other_modifier"] = compare(both, "f", "s_loss_100", n_boot=2000, n_perm=4000)
    # common cycle horizon (interpolated between measured cycles, no extrapolation)
    out["common_horizon"] = {}
    for h in (50, 100, 200):
        col = f"s_loss_at{h}"
        d = G[G.usable & G[col].notna()].copy()
        d["label3"] = d.material.map(lab).fillna("not_reported")
        d["modified"] = d.label3.isin(["Se", "Te", "other"]); d["carb"] = d["class"] == "carbonate"
        if d.modified.sum() >= 5:
            out["common_horizon"][str(h)] = {"modified": compare(d, "modified", col, n_boot=2000, n_perm=4000),
                                             "carbonate": compare(d[d["class"] != "not reported"], "carb", col, n_boot=2000, n_perm=4000)}
    # strata of test length
    out["by_span"] = []
    for lo, hi in ((20, 60), (60, 150), (150, 400), (400, 5000)):
        d = g[(g.span >= lo) & (g.span < hi)]
        out["by_span"].append({"span": [lo, hi], "n": int(len(d)), "median_all": float(d.s_loss_100.median()),
                               "n_modified": int(d.modified.sum()), "median_modified": float(d[d.modified].s_loss_100.median()) if d.modified.sum() else None,
                               "median_unmodified": float(d[~d.modified].s_loss_100.median())})
    # electrolyte classes: contrasts between known classes (the series without a reported electrolyte are left out)
    gk = g[g["class"] != "not reported"]
    out["series_without_reported_electrolyte"] = {"series": int((g["class"] == "not reported").sum()),
                                                  "publications": int(g[g["class"] == "not reported"].paper.nunique())}
    out["carbonate_vs_other"] = compare(gk, "carb", "s_loss_100")
    out["carbonate_vs_other_including_unknown_class"] = compare(g, "carb", "s_loss_100")
    liq = gk[gk["class"] != "polymer / solid"]
    out["carbonate_vs_other_liquids"] = compare(liq, "carb", "s_loss_100", n_boot=2000, n_perm=4000)
    out["polymer_solid_vs_rest"] = compare(gk.assign(f=gk["class"] == "polymer / solid"), "f", "s_loss_100", n_boot=2000, n_perm=4000)
    out["polymer_solid_vs_rest_including_unknown_class"] = compare(g.assign(f=g["class"] == "polymer / solid"), "f", "s_loss_100",
                                                                   n_boot=2000, n_perm=4000)
    out["class_table"] = {c: {"n": int(len(d)), "publications": int(d.paper.nunique()), "s_loss_100": q3(d.s_loss_100),
                              "q_loss_100": float(d.q_loss_100.median()), "dV_100": float(d.dV_100.median()), "span": float(d.span.median())}
                          for c, d in g.groupby("class")}
    out["axis_range_fig8"] = {"below_-30": int((g.s_loss_100 < -30).sum()), "above_60": int((g.s_loss_100 > 60).sum()),
                              "min": float(g.s_loss_100.min()), "max": float(g.s_loss_100.max()), "negative": int((g.s_loss_100 < 0).sum())}
    assert g.series_id.is_unique
    g[["series_id", "cell", "paper", "test", "i_mA_g", "basis", "class", "material", "label3", "modified", "span", "ref_cycle", "last_cycle",
       "s_loss_100", "q_loss_100", "dV_100", "s_loss_at50", "s_loss_at100", "s_loss_at200", "median_rms"]].to_csv(OUT / "a3_series.csv", index=False)
    return out


def pairs_modified(T):
    """Pairs of a modified SPAN and a control cycled in the same electrolyte of one publication (pairs of kind 'material'
    of report/explore/explore_spandb.py: same current within |ln(ia/ib)| <= 0.11 or both currents missing, same
    reference cycle, separator, anode, temperature and format; the mass basis of each member is recorded, and a doped
    material may be reported per gram of S+Se or S+Te while its control is reported per gram of S).  Each member carries the label3 of its
    material; a control is either stated to be unmodified or has no statement.  Differences are modified minus control
    at the last common cycle."""
    mats = T["materials"].set_index("material_id").to_dict("index")
    lab = {mid: label3(m) for mid, m in mats.items()}
    P = pd.read_csv(ROOT / "report" / "explore" / "tables" / "cycling_pairs_within_paper.csv")
    m = P[P.kind == "material"].copy()
    for side in ("better", "worse"):
        m["label_" + side] = m["material_" + side].map(lab).fillna("not_reported")
    mod_b, mod_w = m.label_better.isin(["Se", "Te", "other"]), m.label_worse.isin(["Se", "Te", "other"])
    # the same classification as the dopant of analyze_spandb used before
    assert ((m.dopant_better != "none") == mod_b).all() and ((m.dopant_worse != "none") == mod_w).all()
    dop = m[mod_b != mod_w].copy()
    sgn = np.where(mod_b[dop.index], 1.0, -1.0)
    pick = lambda a, b: np.where(sgn > 0, dop[a], dop[b])         # noqa: E731
    dop["d_capacity"] = dop.gap_capacity * sgn; dop["d_scale"] = dop.gap_material * sgn; dop["d_voltage_mV"] = dop.gap_voltage_mV * sgn
    dop["modifier"] = pick("label_better", "label_worse")
    dop["modified_cell"], dop["control_cell"] = pick("better", "worse"), pick("worse", "better")
    dop["control_label"] = pick("label_worse", "label_better")
    dop["modified_series"], dop["control_series"] = pick("series_better", "series_worse"), pick("series_worse", "series_better")
    dop["modified_test"], dop["control_test"] = pick("test_better", "test_worse"), pick("test_worse", "test_better")
    dop["i_mA_g_modified"], dop["i_mA_g_control"] = pick("i_mA_g_better", "i_mA_g_worse"), pick("i_mA_g_worse", "i_mA_g_better")
    if dop.duplicated(["modified_series", "control_series"]).any():
        raise ValueError("a pair of series occurs twice")

    def summary(d):
        pp = d.groupby("paper")[["d_capacity", "d_scale", "d_voltage_mV"]].median()
        k = int((pp.d_scale > 0).sum())
        return {"pairs": int(len(d)), "publications": int(len(pp)),
                "pairs_modified_higher_scale": int((d.d_scale > 0).sum()), "pairs_modified_higher_capacity": int((d.d_capacity > 0).sum()),
                "publication_medians_positive_scale": k,
                "median_over_publications_scale_points": float(100 * pp.d_scale.median()),
                "median_over_publications_capacity_points": float(100 * pp.d_capacity.median()),
                "median_over_pairs_scale_points": float(100 * d.d_scale.median()),
                "median_over_pairs_capacity_points": float(100 * d.d_capacity.median()),
                "sign_test_p_publications": float(stats.binomtest(k, len(pp)).pvalue),
                "voltage_sign_test_p": float(stats.binomtest(int((pp.d_voltage_mV > 0).sum()), len(pp)).pvalue)}

    out = summary(dop)
    out["orientation"] = "modified minus control, last common cycle"
    out["controls_by_label"] = dop.control_label.value_counts().to_dict()
    out["pairs_with_both_currents_missing"] = int(dop.i_mA_g_modified.isna().sum())
    out["modifiers"] = dop.groupby("paper").modifier.first().value_counts().to_dict()
    out["explicit_controls_only"] = summary(dop[dop.control_label == "unmodified_stated"])
    out["explicit_controls_only"]["publications_left_out"] = sorted(set(dop.paper) - set(dop[dop.control_label == "unmodified_stated"].paper))
    dop["basis_modified"], dop["basis_control"] = pick("basis_better", "basis_worse"), pick("basis_worse", "basis_better")
    out["pairs_with_different_mass_basis"] = int((dop.basis_modified != dop.basis_control).sum())
    out["rows"] = dop[["paper", "modified_cell", "control_cell", "control_label", "modifier", "modified_test", "control_test",
                       "i_mA_g_modified", "i_mA_g_control", "basis_modified", "basis_control", "ref_cycle", "cycle", "d_capacity",
                       "d_scale", "d_voltage_mV"]].to_dict("records")
    other = {}
    for kind in ("electrolyte", "additive", "material"):
        d = P[P.kind == kind]
        pp2 = d.groupby("paper")[["gap_capacity", "gap_material"]].median()
        other[kind] = {"pairs": int(len(d)), "publications": int(len(pp2)), "capacity_gap_points": float(100 * pp2.gap_capacity.median()),
                       "scale_gap_points": float(100 * pp2.gap_material.median()),
                       "note": "the cell with the higher capacity is 'better' by construction: descriptive, not a test"}
    out["unsigned_pairs_by_kind"] = other
    return out


def sulfur_content():
    M = pd.read_csv(ROOT / "report" / "explore" / "tables" / "midpoint_all_tests.csv")
    d = M.dropna(subset=["s_frac", "midpoint_V"]).copy()
    d["S"] = 100 * d.s_frac
    d["mid"] = 1000 * d.midpoint_V
    d["S_mean"] = d.groupby("paper").S.transform("mean")
    d["S_within"] = d.S - d.S_mean
    out = {"cells": int(len(d)), "publications": int(d.paper.nunique()),
           "publications_with_two_or_more_S_values": int((d.groupby("paper").S.nunique() >= 2).sum())}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m0 = smf.mixedlm("mid ~ S", d, groups=d["paper"]).fit(reml=True)
        m1 = smf.mixedlm("mid ~ S_within + S_mean", d, groups=d["paper"]).fit(reml=True)
    def co(m, k):  # noqa: E306
        ci = m.conf_int().loc[k]
        return {"slope_mV_per_wt": float(m.params[k]), "ci95": [float(ci[0]), float(ci[1])], "p": float(m.pvalues[k])}
    out["random_intercept"] = co(m0, "S")
    out["within_publication"] = co(m1, "S_within")
    out["between_publication"] = co(m1, "S_mean")
    w = d[d.groupby("paper").S.transform("nunique") >= 2]
    out["within_sample"] = {"cells": int(len(w)), "publications": int(w.paper.nunique()), "sd_S_within_wt": float(w.S_within.std()),
                            "sd_S_between_wt": float(d.groupby("paper").S.mean().std())}
    slopes = []
    for p, x in w.groupby("paper"):
        if x.S.max() - x.S.min() >= 1.0:
            slopes.append({"paper": p, "n": int(len(x)), "S_range": float(x.S.max() - x.S.min()),
                           "slope": float(np.polyfit(x.S, x.mid, 1)[0])})
    out["per_publication_slopes"] = {"n": len(slopes), "positive": int(sum(s["slope"] > 0 for s in slopes)),
                                     "median_slope": float(np.median([s["slope"] for s in slopes])) if slopes else None, "rows": slopes}
    # covariates available in the table
    d2 = d.dropna(subset=["synthesis_T_C"]).copy()
    d2["lni"] = np.log(d2.i_per_gS.where(d2.i_per_gS > 0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m2 = smf.mixedlm("mid ~ S + synthesis_T_C", d2, groups=d2["paper"]).fit(reml=True)
        d3 = d.dropna(subset=["i_per_gS"]).copy(); d3 = d3[d3.i_per_gS > 0]; d3["lni"] = np.log(d3.i_per_gS)
        m3 = smf.mixedlm("mid ~ S + lni", d3, groups=d3["paper"]).fit(reml=True)
    out["with_synthesis_temperature"] = {"n": int(len(d2)), "S": co(m2, "S"), "T": co(m2, "synthesis_T_C")}
    out["with_log_current"] = {"n": int(len(d3)), "S": co(m3, "S"), "lni": co(m3, "lni")}
    out["gap_vs_S"] = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dg = d.assign(gap=1000 * d.gap_V)
        mg = smf.mixedlm("gap ~ S", dg, groups=dg["paper"]).fit(reml=True)
    out["gap_vs_S"] = co(mg, "S")
    return out


def first_cycle(T, K_all):
    F = pd.read_csv(ROOT / "report" / "explore" / "tables" / "first_cycle.csv")
    out = {"cells": int(len(F)), "publications": int(F.paper.nunique()), "ratio_q": q3(F.q1_over_q2),
           "with_q1_per_gS": int(F.q1_per_gS.notna().sum()), "q1_per_gS_q": q3(F.q1_per_gS),
           "share_above_1675": float((F.q1_per_gS.dropna() > 1675).mean())}
    # basis of the first-cycle curve of each cell as stored in the database
    tests = T["tests"].set_index("test_id").to_dict("index")
    raw = {}
    for k in T["curves"].to_dict("records"):
        t = tests.get(k["test_id"])
        if not t or k["direction"] != "discharge" or C.num(k["cycle_number"]) != 1:
            continue
        raw.setdefault(t["cell_id"], set()).add(C.basis_key(k["x_basis"]) or "other")
    F["basis_reported"] = F.cell.map(lambda c: "/".join(sorted(raw.get(c, {"?"}))))
    out["basis_of_first_cycle_curves"] = F.basis_reported.value_counts().to_dict()
    S = F[F.basis_reported == "S"]
    out["reported_per_g_sulfur_only"] = {"cells": int(len(S)), "publications": int(S.paper.nunique()),
                                         "with_valid_capacity": int(S.q1_per_gS.notna().sum()),
                                         "above_1675": int((S.q1_per_gS.dropna() > 1675).sum()), "q1_per_gS_q": q3(S.q1_per_gS),
                                         "share_above_1675": float((S.q1_per_gS.dropna() > 1675).mean()), "ratio_q": q3(S.q1_over_q2)}
    conv = F[(F.basis_reported != "S") & F.q1_per_gS.notna()]
    out["converted_with_reported_sulfur_content"] = {"cells": int(len(conv)), "q1_per_gS_q": q3(conv.q1_per_gS),
                                                     "share_above_1675": float((conv.q1_per_gS.dropna() > 1675).mean())}
    # one row per cell: basis as stored, first discharge per gram of sulfur (empty when it cannot be expressed per gram of
    # sulfur), whether that value was converted from another basis, and the ratio to the later cycle
    F.assign(converted_from_another_basis=(F.basis_reported != "S") & F.q1_per_gS.notna())[
        ["cell", "paper", "basis_reported", "q1_per_gS", "converted_from_another_basis", "q1_over_q2"]].to_csv(OUT / "a3_first_cycle.csv", index=False)
    return out


def z_pairs():
    rows = EXP["charge_curves"]["same_electrode_pairs_fit_vs_model_free"]["rows"]
    R = pd.read_csv(ROOT / "report" / "spandb" / "analysis_v5_rt.csv").set_index("cell")
    out = []
    for r in rows:
        a, b = R.loc[r["a"]], R.loc[r["b"]]
        sd = float(math.hypot(a.sdc_Z if not np.isnan(a.sdc_Z) else a.sd_Z, b.sdc_Z if not np.isnan(b.sdc_Z) else b.sd_Z))
        out.append({"paper": r["paper"], "kind": r["kind"], "a": r["a"], "b": r["b"], "electrolyte_a": a.electrolyte, "additives_a": a.additives,
                    "electrolyte_b": b.electrolyte, "additives_b": b.additives, "Z_a": float(a.Z_cell_ohm_cm2), "Z_b": float(b.Z_cell_ohm_cm2),
                    "dZ_b_minus_a": float(b.Z_cell_ohm_cm2 - a.Z_cell_ohm_cm2), "dZ_stored": r["dZ_fit"], "sd": sd, "z": r["z_score"],
                    "dU0_2_mV": float(b.U0_2_mV - a.U0_2_mV), "dR_charge": r["dR_charge"], "dR_discharge": r["dR_discharge"],
                    "flags_a": a["flags"], "flags_b": b["flags"], "box_edge": [str(a.box_edge), str(b.box_edge)],
                    "loading": [a.loading_S_mg_cm2, b.loading_S_mg_cm2]})
    P = pd.DataFrame(out)
    P.to_csv(OUT / "a3_z_pairs.csv", index=False)
    ch = P.dropna(subset=["dR_charge"])
    return {"pairs": int(len(P)), "publications": int(P.paper.nunique()), "orientation": "B minus A, cells in the order of the database",
            "consistent_with_stored": bool(np.allclose(P.dZ_b_minus_a, P.dZ_stored, atol=1e-6)),
            "abs_z_above_2": int((P.z.abs() > 2).sum()), "with_charge_slope": int(len(ch)), "publications_with_charge_slope": int(ch.paper.nunique()),
            "same_sign_as_charge_slope": int((np.sign(ch.dZ_b_minus_a) == np.sign(ch.dR_charge)).sum()),
            "spearman_charge": [float(x) for x in stats.spearmanr(ch.dZ_b_minus_a, ch.dR_charge)],
            "rows": P[["paper", "a", "b", "dZ_b_minus_a", "sd", "z", "dU0_2_mV", "dR_charge", "dR_discharge"]].to_dict("records")}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    T = C.tables(SP)
    meta = C.cell_meta(SP, T)
    K_all = C.curves(SP, T)
    K = [k for k in K_all if k["room_T"]]
    res = {"fade": fade(T, meta, K), "pairs_modified": pairs_modified(T), "sulfur_content": sulfur_content(),
           "first_cycle": first_cycle(T, K_all), "z_pairs": z_pairs(),
           "screen_48_tests": EXP["fade_predictors"]["screen"]}
    C.jdump(res, OUT / "a3_statistics.json")
    print("written")


if __name__ == "__main__":
    main()
