"""Step 1 (2026-11-27): is "carbonate cells keep their active sulfur" robust?

The claim (docs/SPANDB_CYCLES.md, 2026-11-21): per 100 cycles, carbonate cells lose 1.0 % of their active sulfur and
cells in the other electrolytes 5.4 % (42 series, Mann-Whitney p = 0.007).  Checks made here:

  A  replication and inference with papers as the unit (per-paper medians, permutation of the electrolyte label
     between papers, bootstrap of papers, leave one paper out)
  B  covariates (mixed models with a random effect per paper: span, reference cycle, model rate, loading, S content,
     doping) and choices of the analysis (misfit threshold, minimum span, reference cycle, fixed horizons)
  C  a MODEL-FREE version of the per-cycle decomposition (datasets.register: stretch of the capacity axis + uniform
     voltage loss, relative to the reference curve of the same cell); checked against the network on the same cycles
     and against simulated aged cells (register_known_truth.py)
  D  the same comparison on EVERY cycling series of SPAN-DB with the model-free numbers (no rate fit needed):
     selection of the 42 series, all series, liquids only, matched references and horizons
  E  within-paper contrasts (papers that cycle the same kind of cell in carbonate and in another liquid electrolyte)
  F  the capacity retention that the papers REPORT in their text and tables (scalars table; a third, independent sample)

    python report/explore/robustness_cycles.py --spandb <SPAN-DB folder>

Outputs: report/explore/robustness_cycles.json, tables/cycling_model_free_ref10.csv, figures/rob_*.png
"""
import argparse
import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
import statsmodels.formula.api as smf  # noqa: E402

import common as C  # noqa: E402
import datasets as D  # noqa: E402

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#E6E6E6", "axes.axisbelow": True, "legend.frameon": False})


def nscore(x):
    r = stats.rankdata(x)
    return stats.norm.ppf((r - 0.5) / len(r))


def two_groups(df, y, label="carb", n_perm=5000, boot=3000, full=True):
    """Carbonate (label 1) against the rest (label 0) for outcome y: medians, Mann-Whitney by series and by paper,
    permutation of the label between papers, bootstrap of papers for the difference of medians."""
    d = df[df[y].notna()]
    a, b = d[d[label] == 1][y], d[d[label] == 0][y]
    if len(a) < 3 or len(b) < 3:
        return {"n_carbonate": int(len(a)), "n_other": int(len(b)), "note": "too few"}
    pp = d.groupby(["paper", label])[y].median().reset_index()
    pa, pb = pp[pp[label] == 1][y], pp[pp[label] == 0][y]
    out = {"n_carbonate": int(len(a)), "n_other": int(len(b)), "papers": int(d.paper.nunique()),
           "papers_carbonate": int(len(pa)), "papers_other": int(len(pb)),
           "median_carbonate": float(a.median()), "median_other": float(b.median()),
           "iqr_carbonate": [float(a.quantile(.25)), float(a.quantile(.75))],
           "iqr_other": [float(b.quantile(.25)), float(b.quantile(.75))],
           "p_series": float(stats.mannwhitneyu(a, b).pvalue), "p_paper": float(stats.mannwhitneyu(pa, pb).pvalue)}
    if full:
        md = lambda x: x[x[label] == 0][y].median() - x[x[label] == 1][y].median()       # noqa: E731
        out["p_permutation_papers"] = C.cluster_perm(d, md, label, n=n_perm)["p"]
        out["median_difference"] = float(md(d))
        out["median_difference_ci95_boot_papers"] = C.cluster_boot(d, md, n=boot)
    return out


def mixed_carb(df, y, covs=()):
    """Mixed model on the normal scores of y: carbonate indicator + covariates, random intercept per paper."""
    d = df.dropna(subset=[y, *covs]).copy()
    if len(d) < 12 or d.paper.nunique() < 6:
        return {"n": int(len(d)), "note": "too few"}
    d["yn"] = nscore(d[y])
    f = "yn ~ carb" + "".join(f" + {c}" for c in covs)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = smf.mixedlm(f, d, groups=d["paper"]).fit(reml=True)
        ci = m.conf_int().loc["carb"]
        return {"formula": f, "n": int(len(d)), "papers": int(d.paper.nunique()), "beta_carbonate": float(m.params["carb"]),
                "ci95": [float(ci[0]), float(ci[1])], "p": float(m.pvalues["carb"])}
    except Exception as exc:                                             # noqa: BLE001
        return {"formula": f, "n": int(len(d)), "error": repr(exc)}


def add_cov(u, rate_col):
    u = u.copy()
    u["carb"] = (u["class"] == "carbonate").astype(int)
    u["lnspan"] = np.log(u["span"].astype(float))
    u["lnref"] = np.log(u["ref_cycle"].astype(float))
    u["lnrate"] = np.log(u[rate_col].astype(float))
    u["lnload"] = np.log(u["loading_S_mg_cm2"].astype(float))
    u["doped"] = (u["dopant"] != "none").astype(int)
    return u


# ---------------------------------------------------------------------------------------------------------------
def part_ab(meta, is_room_T=None):
    """Network-based series: replication, paper-level inference, covariates, analysis choices."""
    S, _ = D.model_series(meta)
    u = add_cov(S[S.usable & S.w_loss_100.notna()], "model_rate_C")
    u["room_T"] = [is_room_T(c, t) if is_room_T else True for c, t in zip(u.cell, u.test)]
    out = {"n_series": int(len(u)), "n_cells": int(u.cell.nunique()), "n_papers": int(u.paper.nunique()),
           "papers_in_both_groups": int((u.groupby("paper").carb.nunique() > 1).sum()),
           "active_sulfur_loss_per_100": two_groups(u, "w_loss_100"),
           "voltage_loss_per_100_mV": two_groups(u, "dV_100"),
           "measured_capacity_loss_per_100": two_groups(u, "q_loss_100")}
    lopo = []
    for p in u.paper.unique():
        d = u[u.paper != p]
        lopo.append({"paper": p, "p": float(stats.mannwhitneyu(d[d.carb == 1].w_loss_100, d[d.carb == 0].w_loss_100).pvalue),
                     "median_difference": float(d[d.carb == 0].w_loss_100.median() - d[d.carb == 1].w_loss_100.median())})
    out["leave_one_paper_out"] = {"p_range": [min(x["p"] for x in lopo), max(x["p"] for x in lopo)],
                                  "median_difference_range": [min(x["median_difference"] for x in lopo),
                                                              max(x["median_difference"] for x in lopo)]}
    out["group_medians_of_covariates"] = {k: {"carbonate": float(u[u.carb == 1][k].median()), "other": float(u[u.carb == 0][k].median())}
                                          for k in ("span", "ref_cycle", "model_rate_C", "loading_S_mg_cm2", "s_frac")}
    out["mixed_models"] = [mixed_carb(u, "w_loss_100", c) for c in
                           ((), ("lnspan",), ("lnspan", "lnref"), ("lnrate",), ("lnload",), ("s_frac",), ("doped",),
                            ("lnspan", "lnref", "lnrate"), ("lnspan", "lnref", "lnrate", "lnload"))]
    dw = u.assign(yw=np.clip(u.w_loss_100, u.w_loss_100.quantile(.05), u.w_loss_100.quantile(.95)))
    ols = smf.ols("yw ~ carb", dw).fit(cov_type="cluster", cov_kwds={"groups": dw["paper"]})
    out["ols_winsorized_cluster_robust"] = {"beta_carbonate_pct_per_100": float(ols.params["carb"]),
                                            "ci95": [float(v) for v in ols.conf_int().loc["carb"]], "p": float(ols.pvalues["carb"])}
    grid = []
    for thr in (15.0, 20.0, 25.0, 30.0, 40.0, 1e9):
        for ms in (20, 50, 100):
            S2, _ = D.model_series(meta, thr=thr, min_span=ms)
            u2 = add_cov(S2[S2.usable], "model_rate_C")
            grid.append({"misfit_threshold_mV": thr if thr < 1e8 else None, "min_span": ms,
                         **two_groups(u2, "w_loss_100", full=False)})
    out["analysis_choices"] = {"threshold_and_span": grid}
    ch = out["analysis_choices"]
    ch["room_temperature_rate_fit_and_cycling_test_only"] = {"series_left_out": int((~u.room_T).sum()), **two_groups(u[u.room_T], "w_loss_100", full=False)}
    ch["rate_described_only"] = two_groups(u[u.rate_described], "w_loss_100", full=False)
    ch["not_rate_described"] = two_groups(u[~u.rate_described], "w_loss_100", full=False)
    ch["one_series_per_cell"] = two_groups(u.sort_values("span", ascending=False).groupby("cell").first().reset_index(), "w_loss_100", full=False)
    ch["liquids_only"] = two_groups(u[u["class"] != "polymer / solid"], "w_loss_100", full=False)
    ch["carbonate_vs_dilute_ether"] = two_groups(u[u["class"].isin(["carbonate", "ether (dilute)"])], "w_loss_100", full=False)
    for rm in (5, 10):
        S2, _ = D.model_series(meta, ref_min_cycle=rm)
        ch[f"reference_from_cycle_{rm}"] = two_groups(add_cov(S2[S2.usable], "model_rate_C"), "w_loss_100", full=False)
    for h in (50, 100, 200):
        ch[f"loss_at_{h}_cycles_after_reference"] = two_groups(u, f"w_loss_at{h}", full=False)
    return out, u


def part_c(K, meta, run):
    """Model-free registration against the network on the same described cycles."""
    byc = {k["curve"]: k for k in K}
    rows = []
    for f in sorted(Path(run).glob("*.json")):
        if f.name.startswith("summary"):
            continue
        r = json.loads(f.read_text())
        if r.get("status") != "fitted":
            continue
        for s in r["series"]:
            ref = next((c for c in s["cycles"] if c.get("status") == "reference"), None)
            if not ref or ref["curve_id"] not in byc:
                continue
            kr = byc[ref["curve_id"]]
            for c in s["cycles"]:
                if c.get("status") != "described" or c["curve_id"] not in byc:
                    continue
                g = D.register(kr["q"], kr["V"], byc[c["curve_id"]]["q"], byc[c["curve_id"]]["V"])
                if g is None:
                    continue
                ft = c["fits"]["scaled"]
                rows.append({"cell": r["cell"], "cycle": c["cycle"], "w_rel": ft["w_rel"], "dV_net": ft["dV_mV"], "s": g["s"],
                             "dV_reg": g["dV_mV"], "rms_reg": g["rms_mV"], "rms_net": ft["rms_mV"]})
    d = pd.DataFrame(rows)
    out = {"n_cycles": int(len(d)), "n_cells": int(d.cell.nunique()),
           "active_material": {"pearson": float(np.corrcoef(d.w_rel, d.s)[0, 1]), "spearman": float(stats.spearmanr(d.w_rel, d.s).statistic),
                               "median_abs_difference": float(np.median(abs(d.s - d.w_rel))),
                               "p90_abs_difference": float(np.percentile(abs(d.s - d.w_rel), 90)),
                               "mean_difference_reg_minus_net": float(np.mean(d.s - d.w_rel))},
           "voltage_loss_mV": {"pearson": float(np.corrcoef(d.dV_net, d.dV_reg)[0, 1]), "spearman": float(stats.spearmanr(d.dV_net, d.dV_reg).statistic),
                               "median_abs_difference": float(np.median(abs(d.dV_reg - d.dV_net))),
                               "p90_abs_difference": float(np.percentile(abs(d.dV_reg - d.dV_net), 90)),
                               "mean_difference_reg_minus_net": float(np.mean(d.dV_reg - d.dV_net))},
           "median_misfit_mV": {"registration": float(d.rms_reg.median()), "network": float(d.rms_net.median())}}
    kt = HERE / "register_known_truth.json"
    if kt.exists():
        S = [s for r in json.loads(kt.read_text())["results"] for s in r["states"] if "s" in s]
        age = [s for s in S if s["k0_factor"] == 1.0]
        kin = [s for s in S if s["k0_factor"] != 1.0]
        out["known_truth_simulated_cells"] = {
            "n_aged_states": len(age), "max_abs_error_s": float(max(abs(s["s"] - s["alpha"]) for s in age)),
            "dV_over_true_resistance_part": [float(min(s["dV_mV"] / s["dV_true_mV"] for s in age)),
                                             float(np.median([s["dV_mV"] / s["dV_true_mV"] for s in age])),
                                             float(max(s["dV_mV"] / s["dV_true_mV"] for s in age))],
            "kinetic_loss_only_states": {"n": len(kin), "s_range": [float(min(s["s"] for s in kin)), float(max(s["s"] for s in kin))],
                                         "dV_mV_range": [float(min(s["dV_mV"] for s in kin)), float(max(s["dV_mV"] for s in kin))]},
            "note": "the registered voltage loss contains the resistance growth AND the kinetic cost of the same current on "
                    "less active sulfur; the network separates the second part"}
    return out, d


def part_d(K, meta, u_net):
    """Every cycling series of SPAN-DB with the model-free numbers."""
    out = {}
    net_keys = set(zip(u_net.cell, u_net.test))
    keep = {}
    for rm in (2, 5, 10, 20):
        G, GL = D.registered_series(K, meta, ref_min_cycle=rm)
        g = add_cov(G[G.usable & G.s_loss_100.notna()], "i_per_gS")
        gl = GL[GL.dn > 0]
        resid = gl.q_rel - gl.s * gl.x_delta
        res = {"series_found": int(len(G)), "series_usable": int(G.usable.sum()), "series_with_trend": int(len(g)),
               "cells": int(g.cell.nunique()), "papers": int(g.paper.nunique()), "later_cycles": int(len(gl)),
               "median_registration_misfit_mV": float(gl.rms.median()),
               "end_capacity_residual_q_minus_s_x": [float(resid.quantile(.25)), float(resid.median()), float(resid.quantile(.75))],
               "active_material_loss_per_100": two_groups(g, "s_loss_100", n_perm=3000, boot=2000),
               "capacity_loss_per_100": two_groups(g, "q_loss_100", n_perm=3000, boot=2000),
               "voltage_loss_per_100_mV": two_groups(g, "dV_100", n_perm=3000, boot=2000)}
        liq = g[~g["class"].isin(["polymer / solid", "not reported"])]
        res["liquids_only"] = two_groups(liq, "s_loss_100", full=False)
        res["liquids_li_metal"] = two_groups(liq[liq.li_metal.astype(bool)], "s_loss_100", full=False)
        res["carbonate_vs_dilute_ether"] = two_groups(g[g["class"].isin(["carbonate", "ether (dilute)"])], "s_loss_100", full=False)
        res["carbonate_vs_LHCE_HCE_fluorinated"] = two_groups(g[g["class"].isin(["carbonate", "LHCE", "HCE", "fluorinated"])], "s_loss_100", full=False)
        pol = g[g["class"].isin(["carbonate", "polymer / solid"])]
        res["carbonate_vs_polymer_solid"] = {"active_material": two_groups(pol, "s_loss_100", n_perm=3000, boot=2000),
                                             "capacity": two_groups(pol, "q_loss_100", n_perm=3000, boot=2000)}
        res["span_at_least_100"] = two_groups(g[g.span >= 100], "s_loss_100", full=False)
        for h in (50, 100, 200):
            res[f"loss_at_{h}_cycles"] = two_groups(g, f"s_loss_at{h}", full=False)
        res["by_class"] = {cl: {"series": int(len(d)), "papers": int(d.paper.nunique()), "active_material_loss": float(d.s_loss_100.median()),
                                "capacity_loss": float(d.q_loss_100.median()), "voltage_loss_mV": float(d.dV_100.median()),
                                "median_span": float(d.span.median())} for cl, d in g.groupby("class")}
        res["mixed_models"] = [mixed_carb(g, "s_loss_100", c) for c in ((), ("lnspan",), ("lnspan", "lnref"), ("lnspan", "lnref", "doped"),
                                                                        ("lnspan", "lnref", "lnload"), ("lnspan", "lnref", "lnrate"))]
        if rm == 2:
            g["in_network_set"] = [(c, t) in net_keys for c, t in zip(g.cell, g.test)]
            res["selection"] = {
                "inside_network_set": two_groups(g[g.in_network_set], "s_loss_100", full=False),
                "outside_network_set": two_groups(g[~g.in_network_set], "s_loss_100", full=False)}
        out[f"reference_from_cycle_{rm}"] = res
        keep[rm] = (g, GL)
    return out, keep


def part_e(g):
    """Papers that cycle cells in carbonate AND in another liquid electrolyte."""
    liq = g[~g["class"].isin(["polymer / solid", "not reported"])]
    n = liq.groupby("paper").carb.nunique()
    rows = []
    for p in n[n > 1].index:
        d = liq[liq.paper == p]
        rows.append({"paper": p, "n_carbonate": int((d.carb == 1).sum()), "n_other": int((d.carb == 0).sum()),
                     "other_classes": sorted(set(d[d.carb == 0]["class"])),
                     "active_material_loss_other_minus_carbonate": float(d[d.carb == 0].s_loss_100.median() - d[d.carb == 1].s_loss_100.median()),
                     "capacity_loss_other_minus_carbonate": float(d[d.carb == 0].q_loss_100.median() - d[d.carb == 1].q_loss_100.median()),
                     "voltage_loss_other_minus_carbonate_mV": float(d[d.carb == 0].dV_100.median() - d[d.carb == 1].dV_100.median())})
    w = pd.DataFrame(rows)
    x = w.active_material_loss_other_minus_carbonate
    return {"papers": int(len(w)), "median_difference": float(x.median()), "carbonate_loses_more_in": int((x < 0).sum()),
            "carbonate_loses_less_in": int((x > 0).sum()), "p_sign": float(stats.binomtest(int((x > 0).sum()), len(x)).pvalue),
            "p_wilcoxon": float(stats.wilcoxon(x).pvalue), "rows": rows}


def part_f(T, meta):
    """Capacity retention after N cycles as REPORTED in the text and tables of the papers (not from digitized curves)."""
    R = D.retention(T, meta)
    r1 = R.sort_values("n_cycles", ascending=False).groupby("cell").first().reset_index()      # the longest test of each cell
    r1["carb"] = (r1["class"] == "carbonate").astype(int)
    r1["lnN"] = np.log(r1.n_cycles)
    r1["doped"] = (r1.dopant != "none").astype(int)
    r1["polymer_solid"] = (r1["class"] == "polymer / solid").astype(int)
    out = {"values": int(len(R)), "cells": int(len(r1)), "papers": int(r1.paper.nunique()),
           "median_cycles": float(r1.n_cycles.median()), "median_retention_pct": float(r1.retention_pct.median()),
           "capacity_loss_per_100_compound": two_groups(r1, "log_loss_100", n_perm=3000, boot=2000),
           "liquids_only": two_groups(r1[~r1["class"].isin(["polymer / solid", "not reported"])], "log_loss_100", full=False),
           "carbonate_vs_dilute_ether": two_groups(r1[r1["class"].isin(["carbonate", "ether (dilute)"])], "log_loss_100", full=False),
           "by_class": {cl: {"cells": int(len(d)), "papers": int(d.paper.nunique()), "loss_per_100": float(d.log_loss_100.median()),
                             "median_cycles": float(d.n_cycles.median())} for cl, d in r1.groupby("class")}}
    d = r1.assign(yn=nscore(r1.log_loss_100))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = smf.mixedlm("yn ~ carb + lnN + doped + polymer_solid", d, groups=d["paper"]).fit()
    out["mixed_model_with_test_length"] = {k: {"beta": float(m.params[k]), "p": float(m.pvalues[k])} for k in ("carb", "lnN", "doped", "polymer_solid")}
    return out


# ---------------------------------------------------------------------------------------------------------------
def figures(u_net, cmp, keep, RES):
    C.FIG.mkdir(exist_ok=True)
    f, ax = plt.subplots(1, 2, figsize=(9.6, 4.3))
    ax[0].plot([0.35, 1.25], [0.35, 1.25], color=C.GRY, lw=1.5)
    ax[0].plot(cmp.w_rel, cmp.s, "o", ms=5, color=C.MAR, alpha=0.7, mew=0)
    ax[0].set_xlabel("active sulfur left, network fit"); ax[0].set_ylabel("active material left, model-free")
    ax[0].set_title(f"r = {np.corrcoef(cmp.w_rel, cmp.s)[0, 1]:.2f}  ({len(cmp)} cycles)", fontsize=11, loc="left")
    ax[1].plot([-120, 380], [-120, 380], color=C.GRY, lw=1.5)
    ax[1].plot(cmp.dV_net, cmp.dV_reg, "o", ms=5, color=C.DGRY, alpha=0.7, mew=0)
    ax[1].set_xlabel("extra voltage loss, network fit [mV]"); ax[1].set_ylabel("voltage loss, model-free [mV]")
    ax[1].set_title(f"r = {np.corrcoef(cmp.dV_net, cmp.dV_reg)[0, 1]:.2f}", fontsize=11, loc="left")
    f.tight_layout(); f.savefig(C.FIG / "rob_register_vs_network.png", dpi=160); plt.close(f)

    g10 = keep[10][0]
    f, ax = plt.subplots(1, 3, figsize=(13.2, 4.4), gridspec_kw={"width_ratios": [1, 1, 1.25]})
    rng = np.random.default_rng(1)
    for a, d, y, ttl in ((ax[0], u_net, "w_loss_100", f"network fits: {len(u_net)} series, {u_net.paper.nunique()} papers"),
                         (ax[1], g10, "s_loss_100", f"model-free, all series: {len(g10)} series, {g10.paper.nunique()} papers")):
        for k, (lab, col) in enumerate((("carbonate", C.MAR), ("other", C.GRY))):
            v = d[d.carb == (1 - k)][y].clip(-30, 70)
            a.plot(k + rng.uniform(-0.22, 0.22, len(v)), v, "o", ms=4.5, color=col, alpha=0.65, mew=0)
            a.plot([k - 0.3, k + 0.3], [v.median()] * 2, color="k", lw=2.2)
            a.text(k, 73, f"median {d[d.carb == (1 - k)][y].median():.1f}", ha="center", fontsize=10)
        a.set_xticks([0, 1], ["carbonate", "other electrolytes"]); a.set_ylim(-32, 80); a.axhline(0, color=C.DGRY, lw=0.8)
        a.set_title(ttl, fontsize=10.5, loc="left")
    ax[0].set_ylabel("active material lost per 100 cycles [%]")
    pn, pa = RES["network_series"]["active_sulfur_loss_per_100"], RES["all_series_model_free"]["reference_from_cycle_10"]["active_material_loss_per_100"]
    ax[0].text(0.5, -27, f"p = {pn['p_series']:.3f} (series), {pn['p_paper']:.3f} (papers)", ha="center", fontsize=10)
    ax[1].text(0.5, -27, f"p = {pa['p_series']:.2f} (series), {pa['p_paper']:.2f} (papers)", ha="center", fontsize=10)
    grid = RES["network_series"]["analysis_choices"]["threshold_and_span"]
    labs, pv, pp = [], [], []
    for r in grid:
        if "p_series" in r:
            labs.append(f"{'no limit' if r['misfit_threshold_mV'] is None else int(r['misfit_threshold_mV'])} mV, span ≥ {r['min_span']}")
            pv.append(r["p_series"]); pp.append(r["p_paper"])
    yy = np.arange(len(labs))[::-1]
    ax[2].plot(pv, yy, "o", color=C.MAR, label="by series"); ax[2].plot(pp, yy, "s", color=C.DGRY, mfc="none", label="by paper")
    ax[2].axvline(0.05, color="k", lw=1, ls="--"); ax[2].set_xscale("log"); ax[2].set_yticks(yy, labs, fontsize=8.5)
    ax[2].set_xlabel("p-value, carbonate vs other (network fits)"); ax[2].legend(fontsize=9, loc="lower left")
    ax[2].set_title("analysis choices: misfit limit and minimum span", fontsize=10.5, loc="left")
    f.tight_layout(); f.savefig(C.FIG / "rob_carbonate.png", dpi=160); plt.close(f)

    w = pd.DataFrame(RES["within_paper"]["rows"]).sort_values("active_material_loss_other_minus_carbonate")
    f, ax = plt.subplots(figsize=(7.4, 4.6))
    v = w.active_material_loss_other_minus_carbonate.clip(-60, 60)
    ax.barh(range(len(w)), v, color=[C.MAR if x < 0 else C.GRY for x in v])
    ax.set_yticks(range(len(w)), [f"{p.split('_')[1]} {p.split('_')[0]} ({', '.join(c)})" for p, c in zip(w.paper, w.other_classes)], fontsize=8.5)
    ax.axvline(0, color="k", lw=1)
    ax.set_xlabel("active material lost per 100 cycles: other electrolyte minus carbonate [%]  (clipped at ±60)")
    ax.set_title("Same paper, carbonate and another liquid electrolyte (model-free)", fontsize=10.5, loc="left")
    f.tight_layout(); f.savefig(C.FIG / "rob_within_paper.png", dpi=160); plt.close(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spandb", default=None)
    ap.add_argument("--cycles-run", default=str(C.ROOT / "results" / "lispan" / "cycles" / "spandb_v5_cycles_all"))
    a = ap.parse_args()
    sp = C.spandb_path(a.spandb)
    T = C.tables(sp)
    meta = C.cell_meta(sp, T)
    K_all = C.curves(sp, T)
    K = [k for k in K_all if k["room_T"]]                 # tests at room temperature (or with no stated temperature)
    (HERE / "tables").mkdir(exist_ok=True)
    RES = {"date": "2026-11-27", "claim": "carbonate 1.0 % vs other 5.4 % of the active sulfur per 100 cycles (42 series, p 0.007)",
           "temperature_rule": "parts D-E use the cycling tests at room temperature only (15-35 degC, or no stated temperature); "
                               "parts A-C test the claim on the series it was made with"}
    T_test = {k["test"]: k["room_T"] for k in K_all}
    fits = pd.read_csv(C.ROOT / "report" / "spandb" / "analysis_v5_rt.csv")
    rt_fit = set(fits[fits.room_temperature].cell)
    RES["network_series"], u_net = part_ab(meta, lambda cell, test: cell in rt_fit and T_test.get(test, True))
    RES["registration_vs_network"], cmp = part_c(K_all, meta, a.cycles_run)
    cmp.to_csv(HERE / "tables" / "register_vs_network.csv", index=False)
    RES["all_series_model_free"], keep = part_d(K, meta, u_net)
    RES["within_paper"] = part_e(keep[10][0])
    RES["reported_retention"] = part_f(T, meta)
    # every test, whatever its temperature (reference from cycle 10), for comparison with part D
    Ga, _ = D.registered_series(K_all, meta, ref_min_cycle=10)
    ga = add_cov(Ga[Ga.usable & Ga.s_loss_100.notna()], "i_per_gS")
    RES["all_temperatures_reference_from_cycle_10"] = {
        "series": int(len(ga)), "papers": int(ga.paper.nunique()),
        "active_material_loss_per_100": two_groups(ga, "s_loss_100", full=False),
        "liquids_only": two_groups(ga[~ga["class"].isin(["polymer / solid", "not reported"])], "s_loss_100", full=False),
        "carbonate_vs_polymer_solid": two_groups(ga[ga["class"].isin(["carbonate", "polymer / solid"])], "s_loss_100", full=False)}
    cols = ["cell", "paper", "class", "test", "i_per_gS", "ref_cycle", "last_cycle", "span", "n_good", "s_last", "q_last", "dV_last",
            "s_loss_100", "q_loss_100", "dV_100", "median_rms", "dopant", "loading_S_mg_cm2", "s_frac", "li_thickness_um",
            "es_ratio", "temperature_C", "format", "year"]
    keep[10][0][cols].to_csv(HERE / "tables" / "cycling_model_free_ref10.csv", index=False)
    figures(u_net, cmp, keep, RES)
    C.jdump(RES, HERE / "robustness_cycles.json")
    n, m = RES["network_series"]["active_sulfur_loss_per_100"], RES["all_series_model_free"]["reference_from_cycle_10"]
    print(f"network fits: {n['median_carbonate']:.1f} vs {n['median_other']:.1f} %/100 cycles, p {n['p_series']:.3f} (series) "
          f"{n['p_paper']:.3f} (papers) {n['p_permutation_papers']:.3f} (permutation of papers)")
    x = m["active_material_loss_per_100"]
    print(f"all series, model-free: {x['median_carbonate']:.1f} vs {x['median_other']:.1f}, p {x['p_series']:.2f} / {x['p_paper']:.2f} "
          f"({m['series_with_trend']} series, {m['papers']} papers)")
    print("written", HERE / "robustness_cycles.json")


if __name__ == "__main__":
    main()
