#!/usr/bin/env python
"""Supporting-Information figures of the JES revision, drawn from the result files of the analysis scripts.

    python paper/jes_revision/make_si_figures.py [figS1 figS2 ...]

Inputs: paper/jes_revision/results/a1..a6, the training histories and reference-case metrics of the four runs
(results/lispan_geo_runs/geo_v5_*/), the stored rate fits (results/lispan/spandb_v5_rt/) and report/explore/tables/.
Outputs: paper/jes_revision/figures/figS*.pdf and .png (600 dpi).  No database access is needed.
"""
from __future__ import annotations

import sys

import numpy as np
from matplotlib.lines import Line2D

from figlib import (BLUE, FIG, GREEN, GREY, INK, LOG, ORANGE, PURPLE, REPO, RES, SKY, SOFT, VERM, W1, W2, col, jload, num,
                    panel, plt, rows, save, strip, wilson, write_log)

A1 = jload(RES / "a1_corpus_ratefits.json")
A2 = jload(RES / "a2_registration.json")
A3 = jload(RES / "a3_statistics.json")
A4 = jload(RES / "a4_fv_tests.json")
A5 = jload(RES / "a5_locked_test_set.json")
RUNS = (("geo_v5_warm_s0", "warm start, seed 0 (used)", BLUE, "o", "-"), ("geo_v5_warm_s1", "warm start, seed 1", SKY, "s", "--"),
        ("geo_v5_s0", "random start, seed 0", VERM, "^", "-"), ("geo_v5_s1", "random start, seed 1", ORANGE, "D", "--"))
RUN = REPO / "results/lispan/spandb_v5_rt"
TAB = REPO / "report/explore/tables"


def ecdf(ax, x, **kw):
    x = np.sort(np.asarray(x, float))
    ax.step(np.r_[x[0], x], np.r_[0, np.arange(1, len(x) + 1) / len(x)], where="post", **kw)


# ------------------------------------------------------------------ S1: four training runs
def figS1():
    design = jload(REPO / "configs/lispan_geo_design_v5.json")
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.5), gridspec_kw=dict(wspace=0.42, left=0.075, right=0.99, top=0.92, bottom=0.18))
    out = {}
    for run, lab, colr, mk, ls in RUNS:
        h = jload(REPO / f"results/lispan_geo_runs/{run}/history.json")["evals"]
        st = np.array([e["step"] for e in h]) / 1e3
        axs[0].plot(st, [e["V_rmse_out_test_mV"] for e in h], color=colr, ls=ls, lw=1.0, label=lab)
        axs[0].plot(st, [e["V_rmse_out_select_mV"] for e in h], color=colr, ls=":", lw=0.8)
        m = jload(REPO / f"results/lispan_geo_runs/{run}/best_metrics.json")
        val = [m[f"V_rmse_out_mV@{c['id']}"] for c in design["eval_cases"] if not c["select"]]
        lock = [A5["runs"][run]["per_case"][c["id"]] for c in A5["cases"]]
        th = [c["theta_A_m"] for c in A5["cases"]]
        axs[1].plot(th, np.maximum(lock, 0.03), mk, color=colr, ms=2.6, mew=0, alpha=0.75)
        ecdf(axs[2], lock, color=colr, ls=ls, lw=1.0)
        out[run] = {"validation_mean": float(np.mean(val)), "validation_max": float(np.max(val)), "locked_mean": float(np.mean(lock)),
                    "locked_median": float(np.median(lock)), "locked_max": float(np.max(lock))}
    axs[0].set_yscale("log"); axs[0].set_ylim(0.5, 60); axs[0].set_xlabel("training step (thousands)"); axs[0].set_ylabel("mean r.m.s. error (mV)")
    axs[1].legend(handles=axs[0].get_lines()[::2], loc="upper left", borderaxespad=0.0, handlelength=2.0, fontsize=5.8)
    axs[0].text(0.97, 0.97, "upper curves: 72 validation cases\ndotted: 24 checkpoint-selection cases", transform=axs[0].transAxes, fontsize=6, color=SOFT, ha="right", va="top")
    axs[1].set_xscale("log"); axs[1].set_yscale("log"); axs[1].axhline(2, color=INK, lw=0.5, ls=(0, (4, 3))); axs[1].axhline(5, color=INK, lw=0.5, ls=(0, (4, 3)))
    axs[1].set_xlabel("transport load Θ (A m$^{-1}$)"); axs[1].set_ylabel("r.m.s. error, locked test set (mV)")
    axs[2].set_xscale("log"); axs[2].axvline(2, color=INK, lw=0.5, ls=(0, (4, 3))); axs[2].axvline(5, color=INK, lw=0.5, ls=(0, (4, 3)))
    axs[2].set_xlabel("r.m.s. error, locked test set (mV)"); axs[2].set_ylabel("cumulative share of 60 cases"); axs[2].set_ylim(0, 1)
    for a, l in zip(axs, "abc"):
        panel(a, l, x=-0.17)
    LOG["figS1"] = out
    save(fig, "figS1_training_runs")


# ------------------------------------------------------------------ S2: mesh convergence of the finite-volume solver
def figS2():
    conv = A4["convergence"]
    fig, ax = plt.subplots(figsize=(W1, 2.4), gridspec_kw=dict(left=0.17, right=0.98, top=0.95, bottom=0.2))
    x = np.arange(len(conv))
    out = []
    for k, (key, lab, colr, mk) in enumerate((("20x10", "20 × 10 volumes", BLUE, "o"), ("40x20", "40 × 20 volumes", ORANGE, "s"),
                                              ("20x10_rtol1e-8", "20 × 10, tolerance 10$^{-8}$", GREY, "x"))):
        y = [c[key]["rms_vs_80x40_mV"] for c in conv]
        ax.plot(x + (k - 1) * 0.12, y, mk, color=colr, ms=4.5, mew=0.9 if mk == "x" else 0, label=lab)
        out.append({key: y})
    ax.axhline(1.0, color=INK, lw=0.5, ls=(0, (4, 3)))
    ax.set_yscale("log"); ax.set_ylim(0.008, 3)
    ax.set_xticks(x, [f"{c['geo']['L_cat_um']:.0f} µm, f = {c['geo']['f']:g}\n{c['rate']:g} C" for c in conv], fontsize=6.5)
    ax.set_ylabel("r.m.s. difference from 80 × 40 (mV)")
    ax.set_xlim(-0.5, 2.5)
    ax.legend(loc="lower right", borderaxespad=0.0)
    LOG["figS2"] = out
    save(fig, "figS2_mesh_convergence")


# ------------------------------------------------------------------ S3: examples of rate fits
def figS3():
    cells = (("2020_Zhang_9b10083_C1", "all criteria, interpolation tested"), ("2018_Chen_06093_C4", "all criteria, calibration only"),
             ("2024_Chen_202422791_C1", "all criteria, interpolation tested"), ("2018_Kuo_11094_C1", "interpolated current not reproduced"),
             ("2023_Wang_144142_C1", "calibration misfit above 25 mV"), ("2019_Wang_201902929_C15", "surrogate differs from solver (Θ = 0.023)"))
    fig, axs = plt.subplots(2, 3, figsize=(W2, 4.3), gridspec_kw=dict(wspace=0.25, hspace=0.3, left=0.07, right=0.99, top=0.91, bottom=0.09))
    out = []
    for ax, (cell, note), letter in zip(axs.ravel(), cells, "abcdef"):
        d = jload(RUN / f"{cell}.json")
        for c in d["curves"]:
            ax.plot(c["q"], c["V"], "o", ms=1.5, color=GREY, mew=0)
            ax.plot(c["q"], c["V_fit"], "-", color=BLUE, lw=1.0)
        worst = {True: 0.0, False: 0.0}
        for p in d["predictions"]:
            if p.get("rms_mV") is None:
                continue
            ok = np.isfinite(np.array(p["V"], float))
            q, v, vd = np.array(p["q"])[ok], np.array(p["V"])[ok], np.array(p["V_data"])[ok]
            mid = bool(p["between"])
            ax.plot(q, vd, "o", ms=1.5, color=GREY, mew=0)
            ax.plot(q, v, color=ORANGE if mid else VERM, lw=1.0, ls=(0, (4, 1.5)) if mid else (0, (1, 1)))
            worst[mid] = max(worst[mid], p["rms_mV"])
        fv = max(c["rms_net_vs_fv_mV"] for c in d["fv_check"]["curves"]) if d.get("fv_check") else np.nan
        txt = f"fit {d['fit']['rms_mV']:.0f} mV"
        if worst[True]:
            txt += f"; interpolated ≤ {worst[True]:.0f} mV"
        if worst[False]:
            txt += f"\nextrapolated ≤ {worst[False]:.0f} mV"
        ax.set_title(f"({letter})  {cell.split('_')[1]} {cell.split('_')[0]}, cell {cell.split('_')[-1]}", fontsize=7, loc="left", pad=3, fontweight="bold")
        ax.text(0.98, 0.97, note + "\n" + txt + f"\nsurrogate vs solver {fv:.1f} mV", transform=ax.transAxes, ha="right", va="top", fontsize=6)
        ax.set_ylim(0.8, 3.45)
        out.append({"cell": cell, "doi": d.get("doi"), "fit_mV": d["fit"]["rms_mV"], "interpolated_max": worst[True], "extrapolated_max": worst[False], "fv": fv})
    axs[1, 1].set_xlabel("discharge capacity (mAh g$^{-1}$, basis of the source)")
    for ax in axs[:, 0]:
        ax.set_ylabel("cell voltage (V)")
    fig.legend(handles=[Line2D([], [], marker="o", ls="none", color=GREY, ms=2.5, label="digitized data"), Line2D([], [], color=BLUE, lw=1.0, label="fit (two currents)"),
                        Line2D([], [], color=ORANGE, lw=1.0, ls=(0, (4, 1.5)), label="interpolated current"),
                        Line2D([], [], color=VERM, lw=1.0, ls=(0, (1, 1)), label="extrapolated current")], loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0))
    LOG["figS3"] = out
    save(fig, "figS3_example_fits")


# ------------------------------------------------------------------ S4: threshold sensitivity of the applicability funnel
def figS4():
    ts, tl = A1["rate_fits"]["threshold_sensitivity"], A1["rate_fits"]["threshold_sensitivity_theta_le_0.006"]
    thr = ["15", "25", "35", "50"]
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.4), sharey=True, gridspec_kw=dict(wspace=0.08, left=0.075, right=0.99, top=0.9, bottom=0.18))
    out = {}
    for ax, d, title in ((axs[0], ts, f"all eligible cells (n = {ts['25']['eligible']})"), (axs[1], tl, f"cells with Θ ≤ 0.006 A m$^{{-1}}$ (n = {tl['25']['eligible']})")):
        x = np.arange(len(thr))
        cal = [d[t]["calibration_within"] for t in thr]; allc = [d[t]["all_criteria"] for t in thr]; itp = [d[t]["interpolation_passed"] for t in thr]
        ax.bar(x - 0.2, cal, 0.38, color=GREY, label="calibration-compatible")
        ax.bar(x + 0.2, itp, 0.38, color=BLUE, label="all criteria, interpolation tested")
        ax.bar(x + 0.2, np.array(allc) - np.array(itp), 0.38, bottom=itp, color="white", ec=BLUE, lw=0.6, hatch="//////", label="all criteria, calibration only")
        for xi, a, b in zip(x, cal, allc):
            ax.text(xi - 0.2, a + 1.5, str(a), ha="center", fontsize=6.5); ax.text(xi + 0.2, b + 1.5, str(b), ha="center", fontsize=6.5)
        ax.set_xticks(x, [f"{t} mV" for t in thr]); ax.set_xlabel("threshold of the voltage misfit")
        ax.set_title(title, fontsize=7, pad=3)
        out[title] = {"calibration": cal, "all_criteria": allc, "interpolation_passed": itp}
    axs[0].set_ylabel("number of cells"); axs[0].legend(loc="upper left", borderaxespad=0.0)
    axs[0].set_ylim(0, 135)
    LOG["figS4"] = out
    save(fig, "figS4_threshold_sensitivity")


# ------------------------------------------------------------------ S5: stress tests of the registration on simulated curves
def figS5():
    R = rows(RES / "a4_stress_rows.csv")
    order = []
    for r in R:
        if r["scenario"] not in order:
            order.append(r["scenario"])
    short = lambda s: (s.replace("discharge stopped at", "stopped at").replace(" of the capacity (profile unchanged)", ", profile unchanged")
                       .replace(" Ohm cm2", " Ω cm²").replace("x0", "× 0").replace("x1", "× 1").replace("x2", "× 2").replace(" -", " −")
                       .replace("inactive 0.25 and resistance 50, ", "aged case*, ").replace(" (40 draws)", ""))
    fig, axs = plt.subplots(1, 3, figsize=(W2, 5.0), sharey=True, gridspec_kw=dict(wspace=0.08, left=0.36, right=0.99, top=0.985, bottom=0.075))
    y = np.arange(len(order))[::-1]
    out = {}
    for yi, sc in zip(y, order):
        rr = [r for r in R if r["scenario"] == sc]
        ds = np.array([num(r["s"]) - num(r["s_true"]) for r in rr]); dv = col(rr, "delta_mV"); rm = col(rr, "rms_mV")
        for ax, v, colr, mk in ((axs[0], ds, BLUE, "o"), (axs[1], dv, ORANGE, "s"), (axs[2], rm, GREY, "D")):
            ax.plot(v, np.full(len(v), yi) + np.linspace(-0.22, 0.22, len(v)), mk, color=colr, ms=2.6, mew=0, alpha=0.8)
        out[sc] = {"s_minus_true": [float(ds.min()), float(ds.max())], "delta_mV": [float(dv.min()), float(dv.max())], "rms_mV": [float(rm.min()), float(rm.max())]}
    axs[0].axvline(0, color=INK, lw=0.5); axs[1].axvline(0, color=INK, lw=0.5)
    axs[0].set_xlabel("s − imposed scale"); axs[1].set_xlabel("voltage translation δ (mV)"); axs[2].set_xlabel("registration misfit (mV)")
    axs[1].set_xscale("symlog", linthresh=10); axs[2].set_xscale("symlog", linthresh=1)
    axs[1].set_xticks([-20, 0, 10, 100], ["−20", "0", "10", "100"]); axs[2].set_xticks([0, 1, 10], ["0", "1", "10"])
    axs[0].set_yticks(y, [short(s) for s in order], fontsize=6.3)
    for ax in axs:
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(-0.7, len(order) - 0.3)
        for yi in y[::2]:
            ax.axhspan(yi - 0.5, yi + 0.5, color=GREY, alpha=0.08, lw=0)
    LOG["figS5"] = out
    save(fig, "figS5_registration_stress_tests")


# ------------------------------------------------------------------ S6: practical identifiability of the capacity scale
def figS6():
    I = rows(RES / "a2_identifiability.csv")
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.5), gridspec_kw=dict(wspace=0.4, left=0.075, right=0.99, top=0.92, bottom=0.2))
    sig = col(I, "signal_5pct_mV"); sig = sig[np.isfinite(sig)]
    axs[0].hist(sig, bins=np.arange(0, 62, 2), color=BLUE, alpha=0.85, ec="white", lw=0.3)
    axs[0].axvline(5, color=INK, lw=0.6, ls=(0, (4, 3)))
    axs[0].set_xlabel("voltage change for a 5 % change of s,\nδ re-optimized (mV, r.m.s.)"); axs[0].set_ylabel("number of later cycles")
    axs[0].text(0.97, 0.95, f"n = {len(sig)}\nmedian {np.median(sig):.1f} mV\n{int((sig < 5).sum())} below 5 mV", transform=axs[0].transAxes, ha="right", va="top", fontsize=6.3)
    for noise, colr, ls in ((3, BLUE, "-"), (5, ORANGE, "--"), (10, VERM, ":")):
        w = col(I, f"s_hi_{noise}") - col(I, f"s_lo_{noise}")
        w = w[np.isfinite(w)]
        ecdf(axs[1], np.maximum(w, 1e-3), color=colr, ls=ls, lw=1.1, label=f"{noise} mV noise")
    axs[1].set_xscale("log"); axs[1].set_xlim(2e-3, 1); axs[1].set_ylim(0, 1.45); axs[1].set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axs[1].axvline(0.1, color=INK, lw=0.6, ls=(0, (4, 3)))
    axs[1].set_xlabel("full width of the interval of s"); axs[1].set_ylabel("cumulative share"); axs[1].legend(loc="upper left", borderaxespad=0.2)
    for key, lab, colr, ls in (("cv_both", "s and δ", BLUE, "-"), ("cv_shift", "δ only (s = 1)", ORANGE, "--"), ("cv_scale", "s only (δ = 0)", VERM, ":")):
        v = col(I, key); v = v[np.isfinite(v)]
        ecdf(axs[2], np.maximum(v, 0.3), color=colr, ls=ls, lw=1.1, label=f"{lab}: median {np.median(v):.0f} mV")
    axs[2].set_xscale("log"); axs[2].set_xlim(1, 500); axs[2].set_ylim(0, 1.45); axs[2].set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axs[2].set_xlabel("held-out misfit (mV)"); axs[2].set_ylabel("cumulative share"); axs[2].legend(loc="upper left", borderaxespad=0.2, fontsize=5.6, handlelength=1.6)
    for a, l in zip(axs, "abc"):
        panel(a, l, x=-0.17)
    LOG["figS6"] = {"n": int(len(sig)), "signal_median": float(np.median(sig)), "signal_below_5": int((sig < 5).sum())}
    save(fig, "figS6_identifiability")


# ------------------------------------------------------------------ S7: sensitivity to the settings of the registration
def figS7():
    names = [("base", "settings of the main text"), ("overlap_0.80", "overlap ≥ 80 %"), ("overlap_0.90", "overlap ≥ 90 %"), ("window_5_80", "window 5–80 %"),
             ("window_10_85", "window 10–85 %"), ("window_5_95", "window 5–95 %"), ("fixed_support", "fixed support"), ("reference_cycle_5", "reference at cycle ≥ 5"),
             ("reference_cycle_20", "reference at cycle ≥ 20"), ("stated_ambient_only", "stated 15–35 °C only"), ("curves_without_quality_flag", "curves without quality flag")]
    fig, axs = plt.subplots(1, 3, figsize=(W2, 3.0), sharey=True, gridspec_kw=dict(wspace=0.1, left=0.3, right=0.99, top=0.93, bottom=0.18))
    y = np.arange(len(names))[::-1]
    out = {}
    for yi, (k, lab) in zip(y, names):
        d = A2["base"] if k == "base" else A2["sensitivity"][k]
        q = d["fade10"]["share_scale_q"]
        axs[0].plot([q[0], q[2]], [yi, yi], color=BLUE, lw=0.9); axs[0].plot(q[1], yi, "o", color=BLUE, ms=4, mew=0)
        m = d["trend"]["modified"]
        axs[1].plot(m["median"][0], yi, "^", color=BLUE, ms=4.2, mew=0); axs[1].plot(m["median"][1], yi, "s", color=GREY, ms=3.8, mew=0)
        axs[1].plot(m["median"], [yi, yi], color=GREY, lw=0.6, zorder=0)
        c = d["trend"]["carbonate"]
        axs[2].plot(c["median"][0], yi, "o", color=GREY, ms=4, mew=0); axs[2].plot(c["median"][1], yi, "s", color=ORANGE, ms=3.8, mew=0)
        axs[2].plot(c["median"], [yi, yi], color=GREY, lw=0.6, zorder=0)
        axs[1].text(13.2, yi, "p < 0.001" if m['p_publication_medians'] < 0.001 else f"p = {m['p_publication_medians']:.3f}", va="center", fontsize=6); axs[2].text(13.6, yi, f"p = {c['p_publication_medians']:.2f}", va="center", fontsize=6)
        out[k] = {"series": d["series"], "share_q": q, "modified": m["median"], "p_modified": m["p_publication_medians"], "carbonate": c["median"], "p_carbonate": c["p_publication_medians"]}
    axs[0].axvline(1, color=INK, lw=0.5, ls=":")
    axs[0].set_yticks(y, [f"{lab} ({(A2['base'] if k == 'base' else A2['sensitivity'][k])['series']} series)" for k, lab in names], fontsize=6.3)
    axs[0].set_xlabel("share assigned to the\ncapacity scale (median, IQR)")
    axs[1].set_xlabel("loss of s, % per 100 cycles\n▲ modified   ■ not modified"); axs[2].set_xlabel("loss of s, % per 100 cycles\n● carbonate   ■ other classes")
    for ax in axs[1:]:
        ax.set_xlim(0, 18)
    for ax, l in zip(axs, "abc"):
        ax.tick_params(axis="y", length=0); ax.set_ylim(-0.6, len(names) - 0.4)
        ax.set_title(f"({l})", loc="left", fontsize=8.5, fontweight="bold", pad=2)
    LOG["figS7"] = out
    save(fig, "figS7_registration_sensitivity")


# ------------------------------------------------------------------ S8: common horizon and length of the test
def figS8():
    fd = A3["fade"]
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.8), gridspec_kw=dict(wspace=0.3, left=0.09, right=0.985, top=0.92, bottom=0.3))
    S = rows(RES / "a3_series.csv")
    mod = np.array([r["modified"] == "True" for r in S])
    out = {}
    for j, h in enumerate(("50", "100", "200")):
        v = col(S, f"s_loss_at{h}")
        ch = fd["common_horizon"][h]["modified"]
        for k, (m, colr, mk) in enumerate(((~mod, GREY, "s"), (mod, BLUE, "^"))):
            ok = m & np.isfinite(v)
            strip(axs[0], j + (k - 0.5) * 0.4, v[ok], width=0.13, seed=j * 2 + k, marker=mk, color=colr, ms=2.0, mew=0, alpha=0.4)
            axs[0].plot([j + (k - 0.5) * 0.4 - 0.17, j + (k - 0.5) * 0.4 + 0.17], [np.median(v[ok])] * 2, color=INK, lw=1.3, zorder=5)
        axs[0].text(j, -0.13, f"{ch['n'][1]} vs {ch['n'][0]} series\np = {ch['p_mann_whitney_publication_medians']:.3f}", ha="center", va="top", fontsize=6,
                    transform=axs[0].get_xaxis_transform())
        out[h] = {"n": ch["n"], "median": ch["median"], "p_pub_medians": ch["p_mann_whitney_publication_medians"], "p_mixed": ch["mixed_normal_scores"]["p"]}
    axs[0].set_yscale("symlog", linthresh=10); axs[0].set_ylim(-60, 100)
    axs[0].set_yticks([-50, -10, -5, 0, 5, 10, 50, 100], ["−50", "−10", "−5", "0", "5", "10", "50", "100"])
    axs[0].axhline(0, color=INK, lw=0.5)
    axs[0].set_xticks(range(3), ["50 cycles", "100 cycles", "200 cycles"]); axs[0].tick_params(axis="x", length=0)
    axs[0].set_ylabel("capacity-scale loss at a fixed\nhorizon (% of s)")
    axs[0].legend(handles=[Line2D([], [], marker="s", ls="none", color=GREY, ms=3.5, label="not reported or unmodified"), Line2D([], [], marker="^", ls="none", color=BLUE, ms=3.5, label="modified")],
                  loc="upper left", borderaxespad=0.0)
    bs = fd["by_span"]
    x = np.arange(len(bs))
    axs[1].plot(x, [b["median_unmodified"] for b in bs], "s-", color=GREY, ms=4, label="not reported or unmodified")
    axs[1].plot(x, [b["median_modified"] for b in bs], "^-", color=BLUE, ms=4.5, label="modified")
    axs[1].set_xticks(x, [f"{l}\n{b['n'] - b['n_modified']} / {b['n_modified']}" for l, b in zip(["20–59", "60–149", "150–399", "≥ 400"], bs)])
    axs[1].set_xlabel("test length after the reference (cycles)\nseries: comparison group / modified")
    axs[1].set_ylabel("median capacity-scale loss\n(% of s per 100 cycles)"); axs[1].set_ylim(0, 15); axs[1].legend(loc="upper right", borderaxespad=0.0)
    panel(axs[0], "a", x=-0.12); panel(axs[1], "b", x=-0.14)
    LOG["figS8"] = {"horizon": out, "by_span": bs}
    save(fig, "figS8_horizon_and_length")


# ------------------------------------------------------------------ S9: sulfur content, slopes inside publications
def figS9():
    P = sorted(A3["sulfur_content"]["per_publication_slopes"]["rows"], key=lambda r: r["slope"])
    fig, ax = plt.subplots(figsize=(W1, 3.6), gridspec_kw=dict(left=0.38, right=0.97, top=0.97, bottom=0.13))
    y = np.arange(len(P))
    sl = np.array([p["slope"] for p in P])
    ax.axvline(0, color=INK, lw=0.5)
    w = A3["sulfur_content"]["within_publication"]
    ax.axvspan(w["ci95"][0], w["ci95"][1], color=BLUE, alpha=0.12, lw=0); ax.axvline(w["slope_mV_per_wt"], color=BLUE, lw=0.8)
    for yi, p in zip(y, P):
        ax.plot(np.clip(p["slope"], -22, 22), yi, "o" if abs(p["slope"]) <= 22 else (">" if p["slope"] > 0 else "<"), color=INK, ms=2.5 + 0.9 * min(p["n"], 6), mfc="none", mew=0.8)
    ax.set_yticks(y, [f"{p['paper'].split('_')[1]} {p['paper'].split('_')[0]} ({p['n']}; {p['S_range']:.0f} wt %)" for p in P], fontsize=5.8)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-24, 24); ax.set_ylim(-0.7, len(P) - 0.3)
    ax.set_xlabel("slope of V$_{mid}$ (mV per wt % S)")
    LOG["figS9"] = {"publications": len(P), "positive": int((sl > 0).sum()), "median": float(np.median(sl)), "beyond_axis": int((np.abs(sl) > 22).sum())}
    save(fig, "figS9_sulfur_content_within_publications")


# ------------------------------------------------------------------ S10: first cycle
def figS10():
    F = rows(TAB / "first_cycle.csv")
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.4), gridspec_kw=dict(wspace=0.3, left=0.075, right=0.99, top=0.92, bottom=0.2))
    r = col(F, "q1_over_q2"); r = r[np.isfinite(r)]
    axs[0].hist(np.clip(r, 0.8, 3.0), bins=np.arange(0.8, 3.05, 0.05), color=BLUE, alpha=0.85, ec="white", lw=0.3)
    axs[0].axvline(np.median(r), color=INK, lw=1.0)
    axs[0].set_xlabel("first discharge capacity / capacity of a cycle between 2 and 5"); axs[0].set_ylabel("number of cells")
    axs[0].text(0.97, 0.95, f"n = {len(r)} cells\nmedian {np.median(r):.2f}\n{int((r > 3).sum())} above 3 drawn at 3", transform=axs[0].transAxes, ha="right", va="top", fontsize=6.3)
    q = col(F, "q1_per_gS"); q = q[np.isfinite(q)]
    axs[1].hist(np.clip(q, 0, 3500), bins=np.arange(0, 3600, 100), color=GREY, alpha=0.85, ec="white", lw=0.3)
    axs[1].axvline(1675, color=VERM, lw=0.9, ls=(0, (4, 2)))
    axs[1].text(1640, axs[1].get_ylim()[1] * 0.93, "1,675 mAh g$_S^{-1}$", fontsize=6.3, color=VERM, ha="right")
    axs[1].set_xlabel("first discharge capacity (mAh g$_S^{-1}$)"); axs[1].set_ylabel("number of cells")
    fc = A3["first_cycle"]["reported_per_g_sulfur_only"]
    axs[1].text(0.99, 0.97, f"n = {len(q)} cells, median {np.median(q):.0f}\nreported per g of sulfur only:\n{fc['cells']} cells, median {fc['q1_per_gS_q'][1]:.0f},\n"
                f"{100 * fc['share_above_1675']:.0f} % above 1,675", transform=axs[1].transAxes, ha="right", va="top", fontsize=6.3)
    panel(axs[0], "a", x=-0.12); panel(axs[1], "b", x=-0.12)
    LOG["figS10"] = {"cells": int(len(r)), "ratio_median": float(np.median(r)), "q1_cells": int(len(q)), "q1_median": float(np.median(q))}
    save(fig, "figS10_first_cycle")


ALL = {f"figS{i}": f for i, f in enumerate((figS1, figS2, figS3, figS4, figS5, figS6, figS7, figS8, figS9, figS10), start=1)}

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(ALL)):
        ALL[name]()
    write_log()
