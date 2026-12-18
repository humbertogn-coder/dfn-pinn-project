#!/usr/bin/env python
"""Main-text figures of the JES revision, drawn from the result files of the analysis scripts.

    export SPANDB=/path/to/spandb_final          # only Figure 6a reads digitized curves from the database snapshot
    python paper/jes_revision/make_figures.py [fig1 fig2 ...]

Inputs: paper/jes_revision/results/a1..a5 (this revision), report/explore/tables/*.csv and report/spandb/analysis_v5_rt.csv
(stored analysis tables, reproduced in this revision), results/lispan/spandb_v5_rt/<cell>.json (stored rate fits),
results/lispan/geometry/known_truth_v5_0.2+2.json and the reference-case metrics of the four training runs.
Outputs: paper/jes_revision/figures/figN_*.pdf and .png (600 dpi) and figures.json with the numbers drawn.
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy import stats

from figlib import (BLUE, FIG, GREEN, GREY, GRID, INK, LOG, ORANGE, PURPLE, REPO, RES, SKY, SOFT, VERM, W1, W2, col, jload,
                    num, panel, plt, rows, save, strip, wilson, write_log)

A1 = jload(RES / "a1_corpus_ratefits.json")
A2 = jload(RES / "a2_registration.json")
A3 = jload(RES / "a3_statistics.json")
A5 = jload(RES / "a5_locked_test_set.json")
RATE = rows(RES / "a1_rate_cells.csv")
FITS = {r["cell"]: r for r in rows(REPO / "report/spandb/analysis_v5_rt.csv")}
TAB = REPO / "report/explore/tables"
RUN = REPO / "results/lispan/spandb_v5_rt"


# ------------------------------------------------------------------ Figure 1: data and selection
def fig1():
    c, t, rf, f25, fu = A1["corpus"], A1["corpus"]["temperature"], A1["rate_fits"], A1["rate_fits"]["funnel_25mV"], A2["funnel"]
    groups = [
        ("a", "Literature corpus", [
            ("publications", [("screened", c["screened"]), ("with extracted data", c["publications_with_cells"]),
                              ("with digitized curves", c["publications_with_curves"])]),
            ("curves", [("digitized", c["curves"]), ("voltage vs specific capacity", t["curves_with_points"]),
                        ("nominal ambient or\ntemperature not reported", t["nominal_ambient_or_not_stated"]),
                        ("of these, stated 15–35 °C", t["stated_15_to_35"])])]),
        ("b", "Rate tests: continuum model", [
            ("cells", [("two or more currents", rf["cells_with_two_or_more_currents"]), ("fitted (pair in rate range)", rf["fitted_all"]),
                       ("eligible: ambient test, Li reference", f25["eligible"]),
                       ("calibration-compatible (≤ 25 mV)", f25["calibration_within"]),
                       ("all applicability criteria", f25["all_criteria"])])]),
        ("c", "Cycling tests: registration", [
            ("series", [("two or more cycles", fu["with_two_or_more_cycles"]),
                        ("reference at cycle ≥ 10\nand a later cycle", fu["with_reference_at_cycle_10_or_later_and_a_later_cycle"]),
                        ("accepted", fu["usable"]), ("span ≥ 20 cycles (rates)", fu["usable_with_span_20"]),
                        ("capacity fade ≥ 10 % (balance)", A2["balance"]["series"])])]),
    ]
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.75), gridspec_kw=dict(wspace=0.10, left=0.01, right=0.99, top=0.90, bottom=0.01))
    for ax, (letter, title, blocks) in zip(axs, groups):
        y = 0.0
        ax.set_xlim(0, 1.0)
        for unit, items in blocks:
            top = items[0][1]
            ax.text(0.0, y + 0.55, unit.upper(), fontsize=6, color=SOFT, va="bottom", fontweight="bold")
            y -= 0.25
            for k, (lab, n) in enumerate(items):
                w = 0.80 * n / top
                ax.text(0.0, y + 0.30, lab.replace("\n", " "), va="bottom", ha="left", fontsize=6.6)
                ax.add_patch(Rectangle((0, y - 0.22), w, 0.44, fc=BLUE if k else GREY, ec="none", alpha=0.85 if k else 0.7))
                if lab.startswith("all applicability"):
                    w2 = 0.80 * f25["interpolation_passed"] / top
                    ax.add_patch(Rectangle((w2, y - 0.22), w - w2, 0.44, fc="white", ec=BLUE, lw=0.6, hatch="//////"))
                ax.text(w + 0.02, y, f"{n:,}", va="center", ha="left", fontsize=7.5, fontweight="bold")
                y -= 1.22
            y -= 0.35
        ax.set_ylim(-9.3, 1.1)
        ax.axis("off")
        ax.set_title(f"({letter})  {title}", loc="left", fontsize=8, fontweight="bold", pad=3)
    axs[1].text(0.0, -6.95, f"solid: {f25['interpolation_passed']} cells with a tested intermediate current\n"
                f"hatched: {f25['calibration_only']} cells without one (calibration only)", fontsize=6.2, color=SOFT, va="top")
    axs[2].text(0.0, -6.95, f"accepted series: {A2['base']['cells']} cells, {A2['base']['publications']} publications,\n"
                f"{A2['base']['later_cycles']} later cycles", fontsize=6.2, color=SOFT, va="top")
    LOG["fig1"] = {g[1]: {lab.replace("\n", " "): n for _, items in g[2] for lab, n in items} for g in groups}
    save(fig, "fig1_data_selection")


# ------------------------------------------------------------------ Figure 2: surrogate accuracy and inverse tests
def reference_errors(run="geo_v5_warm_s0"):
    design = jload(REPO / "configs/lispan_geo_design_v5.json")
    m = jload(REPO / f"results/lispan_geo_runs/{run}/best_metrics.json")
    sel, val = [], []
    for c in design["eval_cases"]:
        (sel if c["select"] else val).append((c["theta_A_m"], m[f"V_rmse_out_mV@{c['id']}"]))
    lock = [(c["theta_A_m"], A5["runs"][run]["per_case"][c["id"]]) for c in A5["cases"]]
    return np.array(sel), np.array(val), np.array(lock)


def known_truth():
    d = jload(REPO / "results/lispan/geometry/known_truth_v5_0.2+2.json")
    names = ["U1", "U2", "U3", "b12", "b3", "k1", "u", "Z"]
    acc = {v: {n: [] for n in names} for v in ("v4", "v5_load", "v5_true")}
    for r in d["results"]:
        for vn, ft in r["fits"].items():
            if ft.get("same_as"):
                ft = r["fits"][ft["same_as"]]
            if "err" not in ft:
                continue
            e = ft["err"]
            u1 = e["d"]; u2 = u1 + e["dU0_2"]; u3 = u2 + e["dU0_3rel2"]
            z = e["Z_CC"]
            if vn == "v4":          # fixed-geometry model: resistance per model area -> per area of the simulated cell
                z = ft["params"]["Z_CC"] * 1e4 * 0.767 / (ft["params"]["w_S"] * r["loading_mg_cm2"]) - d["args"]["Z"] * 1e4
            for n, v in zip(names, (u1, u2, u3, e["b_12"], e["b_3"], e["k0_1"], e["w_S"], z)):
                acc[vn][n].append(v)
    return names, {v: {n: np.array(x) for n, x in a.items()} for v, a in acc.items()}


def fig2():
    sel, val, lock = reference_errors()
    th = np.array([num(r["theta_max"]) for r in RATE])
    th = th[np.isfinite(th)]
    fig = plt.figure(figsize=(W2, 2.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.16, 1], width_ratios=[1, 1.05], hspace=0.06, wspace=0.27,
                          left=0.085, right=0.99, top=0.93, bottom=0.15)
    ax = fig.add_subplot(gs[1, 0]); top = fig.add_subplot(gs[0, 0], sharex=ax)
    floor = 0.03
    ax.plot(sel[:, 0], np.maximum(sel[:, 1], floor), "s", mfc="none", mec=GREY, mew=0.7, ms=3.6,
            label=f"checkpoint selection (n = {len(sel)})")
    ax.plot(val[:, 0], np.maximum(val[:, 1], floor), "o", color=BLUE, mew=0, ms=3.6, alpha=0.85,
            label=f"validation, used to choose the run (n = {len(val)})")
    ax.plot(lock[:, 0], np.maximum(lock[:, 1], floor), "^", color=VERM, mew=0, ms=3.8, alpha=0.9,
            label=f"locked test, drawn afterwards (n = {len(lock)})")
    for yv, lab in ((2, "2 mV (target, mean)"), (5, "5 mV (target, every case)")):
        ax.axhline(yv, color=INK, lw=0.6, ls=(0, (4, 3)))
        ax.text(1.2e-5, yv * 1.1, lab, fontsize=6, color=SOFT, va="bottom", ha="left")
    ax.axvline(0.006, color=SOFT, lw=0.6, ls=":")
    ax.text(0.0056, 0.034, "Θ = 0.006", fontsize=6, color=SOFT, va="bottom", ha="right")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e-5, 0.05); ax.set_ylim(floor * 0.85, 300)
    ax.set_xlabel("transport load Θ = I L / ε$^{1.5}$ (A m$^{-1}$)")
    ax.set_ylabel("surrogate − solver voltage, r.m.s. (mV)")
    ax.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.1)
    bins = np.logspace(-5, np.log10(0.05), 28)
    top.hist(th, bins=bins, color=GREY, alpha=0.8)
    top.axis("off")
    top.text(0.0, 1.0, f"published cells at their fastest fitted current (n = {len(th)})", transform=top.transAxes, fontsize=6, color=SOFT,
             va="top")
    panel(top, "a", x=-0.11, y=0.3)

    names, acc = known_truth()
    bx = fig.add_subplot(gs[:, 1])
    lab = {"U1": "U$_1$\n(mV)", "U2": "U$_2$\n(mV)", "U3": "U$_3$\n(mV)", "b12": "b$_{12}$\n(%)", "b3": "b$_3$\n(%)",
           "k1": "k$_1$\n(%)", "u": "u\n(%)", "Z": "Z\n(Ω cm²)"}
    style = (("v4", GREY, "s", "fixed geometry"), ("v5_load", ORANGE, "^", "sulfur loading only (porosity assumed)"),
             ("v5_true", BLUE, "o", "true thickness and porosity"))
    out = {}
    for j, n in enumerate(names):
        for k, (vn, colr, mk, _) in enumerate(style):
            e = np.abs(acc[vn][n])
            x0 = j + (k - 1) * 0.26
            strip(bx, x0, np.maximum(e, 0.02), width=0.07, seed=j * 3 + k, marker=mk, color=colr, ms=2.4, mew=0, alpha=0.45)
            rms = float(np.sqrt(np.mean(acc[vn][n] ** 2)))
            bx.plot([x0 - 0.11, x0 + 0.11], [rms, rms], color=colr, lw=1.6, solid_capstyle="butt")
            out.setdefault(vn, {})[n] = rms
    bx.set_yscale("log"); bx.set_ylim(0.015, 400)
    bx.set_xticks(range(len(names)), [lab[n] for n in names])
    bx.tick_params(axis="x", length=0)
    bx.set_ylabel("absolute error of the recovered parameter")
    bx.legend(handles=[Line2D([], [], marker=mk, color=colr, ls="-", lw=1.6, ms=3.5, label=l) for _, colr, mk, l in style],
              loc="upper left", ncol=1, handletextpad=0.4, borderaxespad=0.1)
    panel(bx, "b", x=-0.10, y=1.0)
    LOG["fig2"] = {"selection_mean": float(sel[:, 1].mean()), "validation_mean": float(val[:, 1].mean()), "validation_max": float(val[:, 1].max()),
                   "locked_mean": float(lock[:, 1].mean()), "locked_max": float(lock[:, 1].max()), "known_truth_rms": out,
                   "cells_theta": int(len(th))}
    save(fig, "fig2_surrogate_inverse")


# ------------------------------------------------------------------ Figure 3: rate fits
def predictions():
    """Misfit of calibration curves, in-between and extrapolated predictions of the eligible cells."""
    cal, mid, ext = [], [], []
    for r in RATE:
        d = jload(RUN / f"{r['cell']}.json")
        cal.append(d["fit"]["rms_mV"])
        for p in d["predictions"]:
            if p.get("rms_mV") is None:
                continue
            (mid if p.get("between") else ext).append(p["rms_mV"])
    return np.array(cal), np.array(mid), np.array(ext)


def loading_bins():
    L = col(RATE, "loading_S_mg_cm2")
    des = np.array([r["described"] == "True" for r in RATE]); good = np.array([r["good"] == "True" for r in RATE])
    ok = np.isfinite(L)
    edges = A1["rate_fits"]["loading"]["quartile_edges"]
    lab = [f"≤ {edges[0]:.2f}", f"{edges[0]:.2f}–{edges[1]:.2f}", f"{edges[1]:.2f}–{edges[2]:.2f}", f"> {edges[2]:.2f}"]
    idx = np.digitize(L[ok], edges, right=True)
    out = []
    for b in range(4):
        m = idx == b
        out.append({"label": lab[b], "n": int(m.sum()), "described": int(des[ok][m].sum()), "good": int(good[ok][m].sum())})
    return out


def fig3(cell="2019_Chen_088186_C2"):
    d = jload(RUN / f"{cell}.json")
    fig = plt.figure(figsize=(W2, 2.7))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=0.42, left=0.07, right=0.995, top=0.92, bottom=0.21)
    ax = fig.add_subplot(gs[0])
    for c in d["curves"]:
        ax.plot(c["q"], c["V"], "o", ms=1.8, color=GREY, mew=0)
        ax.plot(c["q"], c["V_fit"], "-", color=BLUE, lw=1.2)
    ex = {}
    for p in d["predictions"]:
        if p.get("rms_mV") is None:
            continue
        ok = np.isfinite(np.array(p["V"], float))
        q, v, vd = np.array(p["q"])[ok], np.array(p["V"])[ok], np.array(p["V_data"])[ok]
        mid = bool(p["between"])
        ax.plot(q, vd, "o", ms=1.8, color=GREY, mew=0)
        ax.plot(q, v, color=ORANGE if mid else VERM, lw=1.2, ls=(0, (4, 1.5)) if mid else (0, (1, 1)))
        ex["interpolation" if mid else "extrapolation"] = p["rms_mV"]
        ex["label_" + ("interpolation" if mid else "extrapolation")] = p["label"].replace("⁻¹", "$^{-1}$")
    cal_lab = " and ".join(c["label"].replace(" A g⁻¹", "") for c in d["curves"]) + " A g$^{-1}$"
    ax.set_xlabel("discharge capacity (mAh g$^{-1}$, basis of the source)")
    ax.set_ylabel("cell voltage (V)")
    ax.set_ylim(0.85, 2.95)
    ax.legend(handles=[Line2D([], [], marker="o", ls="none", color=GREY, ms=2.5, label="digitized data"),
                       Line2D([], [], color=BLUE, lw=1.2, label=f"fit at {cal_lab} ({d['fit']['rms_mV']:.0f} mV)"),
                       Line2D([], [], color=ORANGE, lw=1.2, ls=(0, (4, 1.5)), label=f"interpolated, {ex['label_interpolation']} ({ex['interpolation']:.0f} mV)"),
                       Line2D([], [], color=VERM, lw=1.2, ls=(0, (1, 1)), label=f"extrapolated, {ex['label_extrapolation']} ({ex['extrapolation']:.0f} mV)")],
              loc="upper right", handlelength=2.2, borderaxespad=0.0)
    panel(ax, "a", x=-0.13)

    bx = fig.add_subplot(gs[1])
    cal, mid, ext = predictions()
    for arr, colr, ls, lab in ((cal, BLUE, "-", f"calibration fit (n = {len(cal)} cells)"),
                               (mid, ORANGE, (0, (4, 1.5)), f"interpolated current (n = {len(mid)})"),
                               (ext, VERM, (0, (1, 1)), f"extrapolated current (n = {len(ext)})")):
        x = np.sort(arr)
        bx.step(np.r_[x[0], x], np.r_[0, np.arange(1, len(x) + 1) / len(x)], where="post", color=colr, ls=ls, lw=1.2, label=lab)
    bx.axvline(25, color=INK, lw=0.6, ls=(0, (4, 3)))
    bx.text(23.5, 0.93, "25 mV", fontsize=6, color=SOFT, ha="right")
    bx.set_xscale("log"); bx.set_xlim(3, 3000); bx.set_ylim(0, 1.0)
    bx.set_xlabel("voltage misfit, r.m.s. (mV)")
    bx.set_ylabel("cumulative share")
    bx.legend(loc="lower right", bbox_to_anchor=(1.04, 0.03), handlelength=1.8, borderaxespad=0.0, fontsize=5.8)
    panel(bx, "b", x=-0.17)

    cx = fig.add_subplot(gs[2])
    bins = loading_bins()
    x = np.arange(4)
    for key, colr, mk, off, lab in (("good", GREY, "s", -0.13, "calibration-compatible"), ("described", BLUE, "o", 0.13, "all criteria")):
        p = np.array([b[key] / b["n"] for b in bins])
        ci = np.array([wilson(b[key], b["n"]) for b in bins])
        cx.errorbar(x + off, p, yerr=[p - ci[:, 0], ci[:, 1] - p], fmt=mk, color=colr, ms=4, mfc=colr if key == "described" else "white",
                    lw=0.8, capsize=1.5, label=lab)
    cx.set_xticks(x, [f"{b['label']}\n{b['described']}/{b['n']}" for b in bins], fontsize=6.1)
    cx.set_ylim(0, 1.0); cx.set_xlim(-0.5, 3.5)
    cx.set_xlabel("sulfur loading (mg$_S$ cm$^{-2}$)")
    cx.set_ylabel("share of cells")
    cx.legend(loc="lower left", borderaxespad=0.2, handletextpad=0.2)
    panel(cx, "c", x=-0.17)
    LOG["fig3"] = {"cell": cell, "doi": d.get("doi"), "fit_mV": d["fit"]["rms_mV"], **ex, "n_calibration": int(len(cal)),
                   "n_interpolated": int(len(mid)), "n_extrapolated": int(len(ext)),
                   "share_interpolated_within_25": float(np.mean(mid <= 25)), "share_extrapolated_within_25": float(np.mean(ext <= 25)),
                   "loading_bins": bins}
    save(fig, "fig3_rate_applicability")


# ------------------------------------------------------------------ Figure 4: effective resistance
def fig4():
    br = {}
    for r in rows(TAB / "rate_test_branches.csv"):          # one row per cell: the rate test with the most currents
        if r["cell"] not in br or num(r["n_currents"]) > num(br[r["cell"]]["n_currents"]):
            br[r["cell"]] = r
    pts = []
    for cell, b in br.items():
        f = FITS.get(cell)
        if not f or f["room_temperature"] != "True" or f["anode_reference"] != "Li":
            continue
        z, rc = num(f["Z_cell_ohm_cm2"]), num(b["R_charge_ohm_cm2"])
        if np.isfinite(z) and np.isfinite(rc):
            pts.append((rc, z, f["described"] == "True", f["good"] == "True", f["paper"]))
    rc = np.array([p[0] for p in pts]); z = np.array([p[1] for p in pts])
    des = np.array([p[2] for p in pts]); good = np.array([p[3] for p in pts])
    fig = plt.figure(figsize=(W2, 3.15))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.25], wspace=0.5, left=0.08, right=0.985, top=0.93, bottom=0.2)
    ax = fig.add_subplot(gs[0])
    lo = 1.0
    zc, rcc = np.maximum(z, lo), np.maximum(rc, lo)
    for m, colr, mk, mfc, lab in ((~good, GREY, "x", GREY, "calibration misfit > 25 mV"), (good & ~des, ORANGE, "s", "white", "calibration-compatible only"),
                                  (des, BLUE, "o", BLUE, "all criteria")):
        ax.plot(rcc[m], zc[m], mk, color=colr, mfc=mfc, mew=0.8, ms=3.6, label=f"{lab} (n = {int(m.sum())})")
    ax.plot([lo, 2000], [lo, 2000], color=INK, lw=0.6, ls=(0, (4, 3)))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo * 0.8, 1500); ax.set_ylim(lo * 0.8, 1500)
    ax.set_xlabel("charge-branch slope d$\\bar{V}_{ch}$/dj (Ω cm²)")
    ax.set_ylabel("fitted effective resistance Z (Ω cm²)")
    ax.legend(loc="upper left", borderaxespad=0.0, handletextpad=0.1)
    nb = int((z < lo).sum())
    ax.text(0.98, 0.03, f"{nb} cells with Z < 1 Ω cm²\ndrawn at 1 Ω cm²", transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=SOFT)
    panel(ax, "a", x=-0.16)

    bx = fig.add_subplot(gs[1])
    P = rows(RES / "a3_z_pairs.csv")
    short = {"electrolyte": "", "additive": ""}
    labs, y = [], np.arange(len(P))[::-1]
    out = []
    for yi, p in zip(y, P):
        dz, sd, dch = num(p["dZ_stored"]), num(p["sd"]), num(p["dR_charge"])
        edge = "True" in p["box_edge"]
        noload = "nan" in p["loading"]
        mfc = "white" if (edge or noload) else BLUE
        bx.errorbar(dz, yi, xerr=2 * sd, fmt="o", color=BLUE, mfc=mfc, ms=4, lw=0.8, capsize=1.5, zorder=3)
        if np.isfinite(dch):
            bx.plot(dch, yi, "D", color=VERM, ms=3.6, mew=0, zorder=4)
        labs.append(f"{p['paper']}, {p['a'].split('_')[-1]}→{p['b'].split('_')[-1]}")
        out.append({"pair": labs[-1], "dZ": dz, "sd": sd, "d_charge_slope": dch, "bound_or_non_unique": edge, "no_reported_loading": noload})
    bx.axvline(0, color=INK, lw=0.6)
    bx.set_xscale("symlog", linthresh=30, linscale=0.8)
    bx.set_xlim(-700, 400)
    bx.set_xticks([-400, -100, -30, 0, 30, 100, 300], ["−400", "−100", "−30", "0", "30", "100", "300"])
    bx.set_yticks(y, labs, fontsize=6.2)
    bx.tick_params(axis="y", length=0)
    bx.set_ylim(-0.7, len(P) - 0.3)
    bx.set_xlabel("difference, cell B − cell A (Ω cm²)")
    bx.legend(handles=[Line2D([], [], marker="o", color=BLUE, ls="-", lw=0.8, ms=4, label="fitted Z (± 2 s.d.)"),
                       Line2D([], [], marker="o", color=BLUE, mfc="white", ls="none", ms=4, label="Z at a bound or loading not reported"),
                       Line2D([], [], marker="D", color=VERM, ls="none", ms=3.6, label="charge-branch slope")],
              loc="upper center", bbox_to_anchor=(0.27, -0.17), ncol=3, borderaxespad=0.0, handletextpad=0.2, columnspacing=0.9, fontsize=6)
    panel(bx, "b", x=-0.40, y=1.04)
    r_all = stats.spearmanr(z, rc); r_good = stats.spearmanr(z[good], rc[good]); r_des = stats.spearmanr(z[des], rc[des])
    LOG["fig4"] = {"cells": int(len(pts)), "spearman_all": float(r_all.statistic), "n_good": int(good.sum()), "spearman_good": float(r_good.statistic),
                   "n_described": int(des.sum()), "spearman_described": float(r_des.statistic), "Z_below_1": nb, "pairs": out}
    save(fig, "fig4_effective_resistance")


from make_figures_b import fig5, fig6, fig7, fig8  # noqa: E402  (second half of the figures)

ALL = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5, "fig6": fig6, "fig7": fig7, "fig8": fig8}

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(ALL)):
        ALL[name]()
    write_log()
