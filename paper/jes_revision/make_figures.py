#!/usr/bin/env python
"""Main-text figures (Figures 1-9), drawn from the result files of the analysis scripts.

    python paper/jes_revision/make_figures.py [fig1 fig2 ...] [--comparison-sample all|restricted]

Every panel is drawn from a result file and its numbers are written to figure_data/ (one CSV per panel) and to
figures/figures.json.  Two panels show digitized curves of single published cells and need inputs that are not part
of the public deposit: Figure 4a (stored rate fit of one cell, results/lispan/spandb_v5_rt/) and Figure 7a (two
discharge curves read from the database snapshot, environment variable SPANDB).  Their points are not written to
figure_data/.  Without these inputs Figures 4 and 7 are not redrawn and the stored files are kept; `--empty-panels`
draws them with the panel left empty.

Figure 7b,c compares registration with the cycle fits of the continuum model (analysis/a8_method_comparison.py).
`--comparison-sample restricted` (default, the sample of the article) leaves out the cycles whose registration is not
accepted and the cells outside the eligible set (SI Section S9); `all` draws every later cycle that the model fits
mark as described.

Outputs: figures/figN_*.pdf and .png (600 dpi), figures/figures.json, figure_data/figN*.csv
"""
from __future__ import annotations

import csv
import os
import sys
from collections import defaultdict

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle
from scipy import stats

from figlib import FIG, HERE, LOG, REPO, RES, col, jload, num, plt, rows, wilson, write_log

W = 6.5                                                   # figure width [in]
INK, SOFT, GREY, BLUE, RUST, TEAL = "#1f2328", "#57606a", "#6e7781", "#0969a8", "#c8501a", "#0b7a6e"
DATA = HERE / "figure_data"
DATA.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "legend.fontsize": 6.8, "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK,
                     "ytick.color": INK, "text.color": INK})

A1 = jload(RES / "a1_corpus_ratefits.json")
A2 = jload(RES / "a2_registration.json")
A3 = jload(RES / "a3_statistics.json")
A5 = jload(RES / "a5_locked_test_set.json")
A7 = jload(RES / "a7_flag_sensitivity.json")
RATE = rows(RES / "a1_rate_cells.csv")
FITS = {r["cell"]: r for r in rows(REPO / "report/spandb/analysis_v5_rt.csv")}
TAB = REPO / "report/explore/tables"
RUN = REPO / "results/lispan/spandb_v5_rt"
SAMPLE = "restricted"
EMPTY_PANELS = False


def write_csv(name, header, body):
    with open(DATA / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(body)


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=600)
    plt.close(fig)
    print("saved", name)


def title(ax, letter, text, x=-0.02):
    ax.text(x, 1.10, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
    ax.text(x + 0.06, 1.10, text, transform=ax.transAxes, fontsize=8.2, fontweight="bold", va="bottom", ha="left")


def interval_rows(ax, labels, mid, lo, hi, colors, fmt=None):
    """Horizontal medians or estimates with intervals, first label at the top."""
    y = np.arange(len(labels))[::-1]
    for yi, m, a, b, c in zip(y, mid, lo, hi, colors):
        ax.errorbar(m, yi, xerr=[[m - a], [b - m]], fmt="o", color=c, ms=5, lw=1.1, capsize=2.5)
        if fmt:
            ax.text(m, yi + 0.22, fmt.format(m).replace("-", "−"), ha="center", va="bottom", fontsize=7, color=c, fontweight="bold")
    ax.set_yticks(y, labels)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.6, len(labels) - 0.3)


# ------------------------------------------------------------------ Figure 1: overview (schematic)
def fig1():
    c = A1["corpus"]
    fig = plt.figure(figsize=(W, 3.9))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")

    def head(x, y, letter, name, sub):
        ax.text(x, y, letter, fontsize=11, fontweight="bold", va="center")
        ax.text(x + 3.3, y, name, fontsize=9, fontweight="bold", va="center")
        ax.text(x + 3.3, y - 3.2, sub, fontsize=7.5, color=SOFT, va="center")

    head(1, 57.5, "a", "Parametric PINN", "Model development with AI agents")
    layers = [(5, [44, 47, 50]), (10, [41.5, 44.5, 47.5, 50.5, 52.5]), (15, [41.5, 44.5, 47.5, 50.5, 52.5]), (20, [45.5, 48.5])]
    for (x0, ys0), (x1, ys1) in zip(layers[:-1], layers[1:]):
        for a in ys0:
            for b in ys1:
                ax.plot([x0, x1], [a, b], color=GREY, lw=0.35, zorder=1)
    for x0, ys0 in layers:
        for a in ys0:
            ax.add_patch(Circle((x0, a), 0.75, fc="white", ec=BLUE, lw=0.9, zorder=2))
    for k, t in enumerate(("Continuum equations", "Reaction kinetics", "Cathode geometry", "Discharge current")):
        ax.text(23.5, 51.8 - 2.9 * k, t, fontsize=8, va="center")
    ax.text(4.3, 38.2, "Validation against finite-volume solutions", fontsize=7.6, va="center")

    head(51, 57.5, "b", "Published Li–SPAN data", "Data extraction with AI agents")
    for k in range(3):
        ax.add_patch(Rectangle((57.5 - 1.3 * k, 44.2 - 1.0 * k), 8.5, 8.5, fc="white", ec=INK, lw=0.8, zorder=3 + k))
    xx = np.linspace(0, 1, 40)
    for k in range(3):
        ax.plot(56.0 + 6.0 * xx, 48.6 - 1.1 * k - 2.6 * xx ** 2.2 / (1 + 0.6 * k), color=TEAL, lw=0.9, zorder=7)
    ax.plot([55.9, 62.3], [50.4, 50.4], color=INK, lw=0.6, zorder=7)
    ax.plot([55.9, 62.3], [43.9, 43.9], color=INK, lw=0.6, zorder=7)
    for k, (n, t) in enumerate(((c["publications_with_cells"], "publications"), (c["cells"], "cell configurations"),
                                (c["curves"], "voltage–capacity curves"))):
        ax.text(75, 51.5 - 3.3 * k, f"{n:,}", fontsize=9, fontweight="bold", ha="right", va="center")
        ax.text(76.2, 51.5 - 3.3 * k, t, fontsize=8, va="center")
    ax.text(76.2, 42.2, f"from {c['reporting_cells_with_curves']['cells']:,} configurations", fontsize=7.2, color=SOFT, va="center")
    ax.text(54.3, 38.2, "Automated checks and visual inspection", fontsize=7.6, va="center")

    def arrow(p, q, color):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=9, lw=1.0, color=color, shrinkA=0, shrinkB=0))

    arrow((12, 36), (12, 29.5), BLUE); ax.text(13.3, 33, "Model", fontsize=7.6, color=BLUE, va="center")
    ax.plot([64, 64, 34.5], [36, 33.2, 33.2], color=TEAL, lw=1.0)
    arrow((34.5, 33.2), (34.5, 29.5), TEAL); ax.text(49, 34.4, "Rate tests", fontsize=7.6, color=TEAL, ha="center", va="center")
    arrow((81, 36), (81, 29.5), TEAL); ax.text(82.3, 33, "Cycling tests", fontsize=7.6, color=TEAL, va="center")

    head(1, 26.5, "c", "Rate capability", "Fit curves at two currents and predict at a third")
    head(51, 26.5, "d", "Capacity fade", "Align later discharges to a reference cycle")

    def curve(x0, y0, wq, level, color, **kw):
        q = np.linspace(0, 1, 120)
        v = level - 0.10 * q - 0.16 * np.exp(-q / 0.05) * (-1) - 0.9 / (1 + np.exp(-(q - 0.93) / 0.025))
        ax.plot(x0 + wq * q, y0 + 13.5 * np.clip(v, 0, None), color=color, **kw)
        return x0 + wq, y0

    for x0 in (7, 57):
        ax.plot([x0, x0, x0 + 24], [19.5, 3.5, 3.5], color=INK, lw=0.8)
        ax.text(x0 + 12, 1.2, "Discharge capacity", fontsize=7.4, ha="center", va="center")
        ax.text(x0 - 2.2, 11.5, "Voltage", fontsize=7.4, rotation=90, ha="center", va="center")
    curve(7, 3.5, 22, 0.86, BLUE, lw=1.4); curve(7, 3.5, 11.5, 0.50, BLUE, lw=1.4)
    curve(7, 3.5, 16.5, 0.66, RUST, lw=1.3, ls=(0, (3, 1.6)))
    ax.plot([32.5, 36.5], [17, 17], color=BLUE, lw=1.6); ax.text(32.5, 14.8, "Fitted curves", fontsize=7.6, va="center")
    ax.plot([32.5, 36.5], [10.5, 10.5], color=RUST, lw=1.4, ls=(0, (3, 1.6)))
    ax.text(32.5, 7.4, "Prediction at a\nheld-out current", fontsize=7.6, va="center")
    curve(57, 3.5, 22, 0.86, INK, lw=1.4); curve(57, 3.5, 15, 0.66, RUST, lw=1.3, ls=(0, (3, 1.6)))
    ax.add_patch(FancyArrowPatch((64.2, 9.6), (64.2, 12.4), arrowstyle="<|-|>", mutation_scale=6, lw=0.8, color=TEAL))
    ax.add_patch(FancyArrowPatch((72.4, 4.4), (78.8, 4.4), arrowstyle="<|-|>", mutation_scale=6, lw=0.8, color=TEAL))
    ax.plot([82.5, 86.5], [17, 17], color=INK, lw=1.6); ax.text(82.5, 14.8, "Reference cycle", fontsize=7.6, va="center")
    ax.plot([82.5, 86.5], [10.5, 10.5], color=RUST, lw=1.4, ls=(0, (3, 1.6))); ax.text(82.5, 8.3, "Later cycle", fontsize=7.6, va="center")
    LOG["fig1"] = {"publications": c["publications_with_cells"], "cells": c["cells"], "curves": c["curves"],
                   "cells_with_curves": c["reporting_cells_with_curves"]["cells"], "note": "schematic; the curves of panels c and d are illustrations"}
    save(fig, "fig1_overview")


# ------------------------------------------------------------------ Figure 2: selection of the data
def fig2():
    c, t, rf, f25, fu = A1["corpus"], A1["corpus"]["temperature"], A1["rate_fits"], A1["rate_fits"]["funnel_25mV"], A2["funnel"]
    groups = [
        ("a", "Literature corpus", [
            ("publications", [("screened", c["screened"]), ("with extracted data", c["publications_with_cells"]),
                              ("with digitized curves", c["publications_with_curves"])]),
            ("curves", [("digitized", c["curves"]), ("voltage vs specific capacity", t["curves_with_points"]),
                        ("nominal ambient or temperature not reported", t["nominal_ambient_or_not_stated"]),
                        ("of these, stated 15–35 °C", t["stated_15_to_35"])])]),
        ("b", "Rate tests: continuum model", [
            ("cells", [("two or more currents", rf["cells_with_two_or_more_currents"]), ("fitted (pair in rate range)", rf["fitted_all"]),
                       ("eligible: ambient test, Li reference", f25["eligible"]),
                       ("calibration-compatible (≤ 25 mV)", f25["calibration_within"]),
                       ("all applicability criteria", f25["all_criteria"])])]),
        ("c", "Cycling tests: registration", [
            ("series", [("two or more cycles", fu["with_two_or_more_cycles"]),
                        ("reference at cycle ≥ 10 and a later cycle", fu["with_reference_at_cycle_10_or_later_and_a_later_cycle"]),
                        ("accepted", fu["usable"]), ("span ≥ 20 cycles (rates)", fu["usable_with_span_20"]),
                        ("capacity fade ≥ 10 % (balance)", A2["balance"]["series"])])]),
    ]
    old_style = {"font.family": "DejaVu Sans", "text.color": "#1a1a1a"}      # this figure keeps the style of the first revision
    with plt.rc_context(old_style):
        _fig2(groups, f25)


def _fig2(groups, f25):
    SOFT = "#555555"
    fig, axs = plt.subplots(1, 3, figsize=(6.75, 2.75), gridspec_kw=dict(wspace=0.10, left=0.01, right=0.99, top=0.90, bottom=0.01))
    body = []
    for ax, (letter, name, blocks) in zip(axs, groups):
        y = 0.0
        ax.set_xlim(0, 1.0)
        for unit, items in blocks:
            top = items[0][1]
            ax.text(0.0, y + 0.55, unit.upper(), fontsize=6, color=SOFT, va="bottom", fontweight="bold")
            y -= 0.25
            for k, (lab, n) in enumerate(items):
                w = 0.80 * n / top
                ax.text(0.0, y + 0.30, lab, va="bottom", ha="left", fontsize=6.6)
                ax.add_patch(Rectangle((0, y - 0.22), w, 0.44, fc="#0072B2" if k else "#8c8c8c", ec="none", alpha=0.85 if k else 0.7))
                if lab.startswith("all applicability"):
                    w2 = 0.80 * f25["interpolation_passed"] / top
                    ax.add_patch(Rectangle((w2, y - 0.22), w - w2, 0.44, fc="white", ec="#0072B2", lw=0.6, hatch="//////"))
                ax.text(w + 0.02, y, f"{n:,}", va="center", ha="left", fontsize=7.5, fontweight="bold")
                body.append((letter, unit, lab, n))
                y -= 1.22
            y -= 0.35
        ax.set_ylim(-9.3, 1.1)
        ax.axis("off")
        ax.set_title(f"({letter})  {name}", loc="left", fontsize=8, fontweight="bold", pad=3)
    axs[1].text(0.0, -6.95, f"solid: {f25['interpolation_passed']} cells with a tested intermediate current\n"
                f"hatched: {f25['calibration_only']} cells without one (calibration only)", fontsize=6.2, color=SOFT, va="top")
    axs[2].text(0.0, -6.95, f"accepted series: {A2['base']['cells']} cells, {A2['base']['publications']} publications,\n"
                f"{A2['base']['later_cycles']} later cycles", fontsize=6.2, color=SOFT, va="top")
    write_csv("fig2_selection", ["panel", "unit", "step", "count"], body)
    LOG["fig2"] = {g[1]: {lab: n for _, items in g[2] for lab, n in items} for g in groups}
    save(fig, "fig2_data_selection")


# ------------------------------------------------------------------ Figure 3: accuracy of the surrogate, recovery of parameters
def reference_errors(run="geo_v5_warm_s0"):
    """Errors of the selected run on the checkpoint-selection and validation cases (stored metrics of the run) and on the
    locked test set (a5)."""
    lock = [(c["id"], c["theta_A_m"], A5["runs"][run]["per_case"][c["id"]]) for c in A5["cases"]]
    sel = val = None
    m_path = REPO / f"results/lispan_geo_runs/{run}/best_metrics.json"
    if m_path.exists():
        design = jload(REPO / "configs/lispan_geo_design_v5.json")
        m = jload(m_path)
        sel = [m[f"V_rmse_out_mV@{c['id']}"] for c in design["eval_cases"] if c["select"]]
        val = [m[f"V_rmse_out_mV@{c['id']}"] for c in design["eval_cases"] if not c["select"]]
    return sel, val, lock


def known_truth():
    """R.m.s. errors of the recovered parameters in the simulated test.  Without the stored fits of that test (public
    package LiSPAN_simulated_tests.zip) the frozen numbers of the panels are read from figure_data/."""
    src = REPO / "results/lispan/geometry/known_truth_v5_0.2+2.json"
    if not src.exists():
        key = {"Fixed geometry": "v4", "Loading only": "v5_load", "Known geometry": "v5_true"}
        rms = defaultdict(dict)
        for r in rows(DATA / "fig3bcd_parameter_recovery.csv"):
            rms[key[r["geometry_given_to_the_fit"]]][r["parameter"]] = float(r["rms_error"])
        old = jload(FIG / "figures.json")["fig3"]
        print("fig3: stored fits of the simulated test not found; frozen panel numbers used")
        return dict(rms), old["true_Z_ohm_cm2"], old["known_truth_cells"]
    d = jload(src)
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
    rms = {v: {n: float(np.sqrt(np.mean(np.array(x) ** 2))) for n, x in a.items()} for v, a in acc.items()}
    return rms, float(d["args"]["Z"] * 1e4), len(d["results"])


def fig3():
    sel, val, lock = reference_errors()
    rms, z_true, n_cells = known_truth()
    cases = (("v4", "Fixed geometry", GREY), ("v5_load", "Loading only", RUST), ("v5_true", "Known geometry", BLUE))
    fig = plt.figure(figsize=(W, 4.3))
    gs = fig.add_gridspec(2, 2, wspace=0.32, hspace=0.62, left=0.085, right=0.985, top=0.90, bottom=0.09)
    ax = fig.add_subplot(gs[0, 0])
    th = np.array([c[1] for c in lock]); er = np.array([c[2] for c in lock])
    ax.plot(th, er, "o", color="#3b4046", ms=3.6, mew=0.3, mec="white")
    ax.axhline(5, color=GREY, lw=0.8, ls=(0, (4, 3)))
    ax.text(3.5e-5, 5.9, "5 mV target", fontsize=7)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_yticks([0.1, 1, 5, 20], ["0.1", "1", "5", "20"]); ax.minorticks_off()
    ax.set_xlabel("Transport load, Θ (A m$^{-1}$)"); ax.set_ylabel("Voltage RMSE (mV)")
    title(ax, "a", "PINN voltage error", x=-0.14)
    write_csv("fig3a_locked_test", ["case", "transport_load_A_m", "voltage_rmse_mV"], lock)

    bx = fig.add_subplot(gs[0, 1])
    for k, (vn, lab, colr) in enumerate(cases):
        bx.bar(np.arange(3) + (k - 1) * 0.25, [rms[vn][n] for n in ("U1", "U2", "U3")], 0.23, color=colr, label=lab)
    bx.set_xticks(range(3), ["$U_1$", "$U_2$", "$U_3$"]); bx.set_yticks([0, 25, 50]); bx.tick_params(axis="x", length=0)
    bx.set_ylabel("RMS error (mV)"); bx.legend(loc="upper left", handlelength=1.2)
    title(bx, "b", "Effective step potentials", x=-0.14)

    for pos, key, name, unit, ticks, letter in ((gs[1, 0], "k1", "Reaction rate constant", "Relative RMS error (%)", [0, 40, 80], "c"),
                                                (gs[1, 1], "Z", "Area-specific resistance", "RMS error (Ω cm²)", [0, 7, 14], "d")):
        cx = fig.add_subplot(pos)
        v = [rms[vn][key] for vn, _, _ in cases]
        cx.bar(range(3), v, 0.58, color=[c[2] for c in cases])
        for j, (x, c) in enumerate(zip(v, cases)):
            cx.text(j, x + 0.012 * max(ticks), f"{x:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=c[2])
        cx.set_xticks(range(3), [c[1] for c in cases]); cx.set_yticks(ticks); cx.tick_params(axis="x", length=0)
        cx.set_ylim(0, 1.12 * max(ticks)); cx.set_ylabel(unit)
        title(cx, letter, name, x=-0.14)
    write_csv("fig3bcd_parameter_recovery", ["geometry_given_to_the_fit", "parameter", "unit", "rms_error"],
              [(lab, n, u, rms[vn][n]) for vn, lab, _ in cases
               for n, u in (("U1", "mV"), ("U2", "mV"), ("U3", "mV"), ("b12", "%"), ("b3", "%"), ("k1", "%"), ("u", "%"), ("Z", "ohm cm2"))])
    old = jload(FIG / "figures.json").get("fig3", {}) if (FIG / "figures.json").exists() else {}     # kept when the run metrics are absent
    LOG["fig3"] = {"locked_cases": len(lock), "locked_mean": float(er.mean()), "locked_max": float(er.max()),
                   "locked_above_5mV": int((er > 5).sum()), "selection_mean": old.get("selection_mean") if sel is None else float(np.mean(sel)),
                   "validation_mean": old.get("validation_mean") if val is None else float(np.mean(val)),
                   "validation_max": old.get("validation_max") if val is None else float(np.max(val)),
                   "known_truth_rms": rms, "known_truth_cells": n_cells, "true_Z_ohm_cm2": z_true,
                   "Z_rms_relative_to_true": {vn: rms[vn]["Z"] / z_true for vn in rms}}
    save(fig, "fig3_surrogate_and_recovery")


# ------------------------------------------------------------------ Figure 4: applicability to rate tests
def predictions():
    """Misfit of the calibration fit and of the scored predictions of the eligible cells (needs the stored rate fits)."""
    out = []
    for r in RATE:
        f = RUN / f"{r['cell']}.json"
        if not f.exists():
            return None
        d = jload(f)
        out.append((r["cell"], "calibration", "", d["fit"]["rms_mV"]))
        for p in d["predictions"]:
            if p.get("rms_mV") is not None:
                out.append((r["cell"], "interpolation" if p.get("between") else "extrapolation", p.get("label", ""), p["rms_mV"]))
    return out


def loading_bins():
    L = col(RATE, "loading_S_mg_cm2")
    des = np.array([r["described"] == "True" for r in RATE]); good = np.array([r["good"] == "True" for r in RATE])
    ok = np.isfinite(L)
    edges = A1["rate_fits"]["loading"]["quartile_edges"]
    lab = [f"≤{edges[0]:.2f}", f"{edges[0]:.2f}–{edges[1]:.0f}", f"{edges[1]:.0f}–{edges[2]:.2f}", f">{edges[2]:.2f}"]
    idx = np.digitize(L[ok], edges, right=True)             # a cell at a shared boundary goes to the lower group
    return [{"label": lab[b], "n": int((idx == b).sum()), "described": int(des[ok][idx == b].sum()),
             "good": int(good[ok][idx == b].sum())} for b in range(4)]


def fig4(cell="2019_Chen_088186_C2"):
    if not (RUN / f"{cell}.json").exists() and not EMPTY_PANELS:
        print("fig4: stored rate fit of the example cell not found; the stored figure is kept (--empty-panels draws panels b and c only)")
        return
    fig = plt.figure(figsize=(W, 2.35))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.1, 1.15], wspace=0.48, left=0.07, right=0.985, top=0.82, bottom=0.21)
    ax = fig.add_subplot(gs[0]); ex = {}
    if (RUN / f"{cell}.json").exists():
        d = jload(RUN / f"{cell}.json")
        hand = [Line2D([], [], marker="o", ls="none", color=INK, ms=2.8, label="Data")]
        for p in d["predictions"]:
            if p.get("rms_mV") is None:
                continue
            ok = np.isfinite(np.array(p["V"], float))
            q, v, vd = np.array(p["q"])[ok], np.array(p["V"])[ok], np.array(p["V_data"])[ok]
            mid = bool(p["between"])
            ax.plot(q[::3], vd[::3], "o", ms=2.0, color=INK, mew=0)
            ln, = ax.plot(q, v, color=BLUE if mid else RUST, lw=1.4, ls="-" if mid else (0, (4, 1.5)),
                          label=p["label"].replace("⁻¹", "$^{-1}$"))
            hand.append(ln)
            ex["interpolation" if mid else "extrapolation"] = p["rms_mV"]
            ex["label_" + ("interpolation" if mid else "extrapolation")] = p["label"]
        ex.update({"fit_mV": d["fit"]["rms_mV"], "calibration_currents": [c["label"] for c in d["curves"]], "doi": d.get("doi")})
        ax.legend(handles=hand, loc="upper right", ncol=3, handlelength=1.6, columnspacing=0.8, handletextpad=0.4, borderaxespad=0.0)
        ax.set_ylim(1.2, 2.48)
    else:
        ax.text(0.5, 0.5, "needs the stored rate fit\nof the example cell", transform=ax.transAxes, ha="center", va="center", color=SOFT)
        print("fig4a: stored rate fit of the example cell not found; panel left empty")
    ax.set_xlabel("Capacity (mAh g$^{-1}$)"); ax.set_ylabel("Cell voltage (V)")
    title(ax, "a", "Discharge predictions", x=-0.18)

    bx = fig.add_subplot(gs[1])
    rf = A1["rate_fits"]
    med = [rf["misfit_all_median_mV"], rf["in_between_predictions"]["median_mV"], rf["extrapolated_predictions"]["median_mV"]]
    cnt = [rf["eligible"]["n"], rf["in_between_predictions"]["n"], rf["extrapolated_predictions"]["n"]]
    P = predictions()
    if P is not None:                                       # same medians, recomputed from the stored fits
        for j, kind in enumerate(("calibration", "interpolation", "extrapolation")):
            x = [p[3] for p in P if p[1] == kind]
            assert len(x) == cnt[j] and abs(np.median(x) - med[j]) < 1e-6, (kind, len(x), np.median(x))
        write_csv("fig4b_prediction_errors", ["cell", "kind", "current", "voltage_rmse_mV"], P)
    colors = (GREY, BLUE, RUST)
    bx.bar(range(3), med, 0.6, color=colors)
    for j, (m, c) in enumerate(zip(med, colors)):
        bx.text(j, m + 0.8, f"{m:.0f}", ha="center", va="bottom", fontsize=8, fontweight="bold", color=c)
    bx.set_xticks(range(3), ["Fit", "Interpolation", "Extrapolation"], fontsize=5.8); bx.tick_params(axis="x", length=0)
    bx.set_yticks([0, 20, 40]); bx.set_ylim(0, 44); bx.set_ylabel("RMSE (mV)")
    title(bx, "b", "Median voltage error", x=-0.2)

    cx = fig.add_subplot(gs[2])
    bins = loading_bins()
    p = np.array([b["described"] / b["n"] for b in bins]); ci = np.array([wilson(b["described"], b["n"]) for b in bins])
    cx.errorbar(range(4), 100 * p, yerr=100 * np.array([p - ci[:, 0], ci[:, 1] - p]), fmt="o", color=BLUE, ms=5, lw=1.1, capsize=2.5)
    cx.set_xticks(range(4), [b["label"] for b in bins]); cx.set_xlim(-0.5, 3.5); cx.set_ylim(0, 100); cx.set_yticks([0, 25, 50, 75, 100])
    cx.set_xlabel("Sulfur loading (mg$_S$ cm$^{-2}$)"); cx.set_ylabel("Cells meeting all criteria (%)")
    title(cx, "c", "Model applicability", x=-0.2)
    write_csv("fig4c_loading_groups", ["sulfur_loading_mgS_cm2", "cells", "calibration_compatible", "all_criteria", "share", "wilson95_low", "wilson95_high"],
              [(b["label"], b["n"], b["good"], b["described"], b["described"] / b["n"], lo, hi) for b, (lo, hi) in zip(bins, ci)])
    LOG["fig4"] = {"cell": cell, **ex, "median_mV": dict(zip(("calibration", "interpolation", "extrapolation"), med)),
                   "n": dict(zip(("calibration_cells", "interpolated_predictions", "extrapolated_predictions"), cnt)), "loading_bins": bins}
    save(fig, "fig4_rate_applicability")


# ------------------------------------------------------------------ Figure 5: charge and discharge polarization
def z_and_charge_slope():
    br = {}
    for r in rows(TAB / "rate_test_branches.csv"):          # one row per cell: the rate test with the most currents
        if r["cell"] not in br or num(r["n_currents"]) > num(br[r["cell"]]["n_currents"]):
            br[r["cell"]] = r
    out = []
    for cell, b in br.items():
        f = FITS.get(cell)
        if not f or f["room_temperature"] != "True" or f["anode_reference"] != "Li":
            continue
        z, rc = num(f["Z_cell_ohm_cm2"]), num(b["R_charge_ohm_cm2"])
        if np.isfinite(z) and np.isfinite(rc):
            out.append({"cell": cell, "paper": f["paper"], "Z": z, "slope": rc, "all_criteria": f["described"] == "True",
                        "calibration_compatible": f["good"] == "True"})
    return out


def fig5():
    pts = z_and_charge_slope()
    d = [p for p in pts if p["all_criteria"]]
    z = np.array([p["Z"] for p in d]); rc = np.array([p["slope"] for p in d])
    fig = plt.figure(figsize=(W, 2.55))
    gs = fig.add_gridspec(1, 2, wspace=0.36, left=0.085, right=0.985, top=0.83, bottom=0.18)
    ax = fig.add_subplot(gs[0])
    ax.plot([0, 350], [0, 350], color=GREY, lw=0.8, ls=(0, (4, 3)))
    ax.plot(rc, z, "o", color=BLUE, ms=4.5, mew=0.4, mec="white", alpha=0.9)
    rho = stats.spearmanr(z, rc).statistic
    ax.text(0.04, 0.93, f"Spearman ρ = {rho:.2f}", transform=ax.transAxes, va="top", fontsize=7.6)
    ax.set_xticks([0, 150, 300, 450]); ax.set_yticks([0, 100, 200, 300]); ax.set_xlim(-8, 570); ax.set_ylim(-8, 360)
    ax.set_xlabel("Charge voltage slope (Ω cm²)"); ax.set_ylabel("Fitted resistance, $Z$ (Ω cm²)")
    title(ax, "a", "Charge and discharge polarization", x=-0.14)
    write_csv("fig5a_resistance_vs_charge_slope", ["cell", "publication", "Z_ohm_cm2", "charge_voltage_slope_ohm_cm2", "all_criteria",
                                                   "calibration_compatible"],
              [(p["cell"], p["paper"], p["Z"], p["slope"], p["all_criteria"], p["calibration_compatible"]) for p in pts])

    bx = fig.add_subplot(gs[1])
    P = [(f"E{i + 1:02d}", p) for i, p in enumerate(rows(RES / "a3_z_pairs.csv"))]
    use = [(k, num(p["dR_charge"]), num(p["dZ_stored"])) for k, p in P if np.isfinite(num(p["dR_charge"]))]
    same = [(k, x, y) for k, x, y in use if x * y > 0]; opp = [(k, x, y) for k, x, y in use if x * y <= 0]
    bx.axhline(0, color=GREY, lw=0.8); bx.axvline(0, color=GREY, lw=0.8)
    bx.plot([x for _, x, _ in same], [y for _, _, y in same], "o", color=BLUE, ms=4.5, mew=0.4, mec="white")
    bx.plot([x for _, x, _ in opp], [y for _, _, y in opp], "D", color=RUST, ms=4.5, mew=0.4, mec="white")
    bx.text(0.96, 0.93, f"Same direction in {len(same)} of {len(use)} pairs", transform=bx.transAxes, ha="right", va="top", fontsize=7.6)
    bx.set_xlabel("Change in charge voltage slope (Ω cm²)"); bx.set_ylabel("Change in fitted $Z$ (Ω cm²)")
    title(bx, "b", "Matched electrolyte pairs", x=-0.14)
    write_csv("fig5b_electrolyte_pairs", ["pair", "change_in_charge_voltage_slope_ohm_cm2", "change_in_fitted_Z_ohm_cm2", "same_direction"],
              [(k, x, y, x * y > 0) for k, x, y in use])
    LOG["fig5"] = {"cells_all_criteria": len(d), "spearman_all_criteria": float(rho), "cells_with_charge_data": len(pts),
                   "spearman_all": float(stats.spearmanr([p["Z"] for p in pts], [p["slope"] for p in pts]).statistic),
                   "median_Z_over_slope_all_criteria": float(np.median(z / rc)), "pairs_with_charge_data": len(use), "pairs_same_direction": len(same)}
    save(fig, "fig5_polarization")


# ------------------------------------------------------------------ Figure 6: sulfur content and electrolyte class
def fig6():
    sc = A3["sulfur_content"]
    b, w = sc["between_publication"], sc["within_publication"]
    fig = plt.figure(figsize=(W, 2.3))
    gs = fig.add_gridspec(1, 2, wspace=0.75, left=0.15, right=0.96, top=0.80, bottom=0.23)
    ax = fig.add_subplot(gs[0])
    ax.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)))
    interval_rows(ax, ["Between studies", "Within studies"], [b["slope_mV_per_wt"], w["slope_mV_per_wt"]], [b["ci95"][0], w["ci95"][0]],
                  [b["ci95"][1], w["ci95"][1]], [BLUE, BLUE], "{:+.1f}")
    ax.set_xlim(-2, 8); ax.set_xlabel("Change in $V_{mid}$ (mV per wt% S)")
    title(ax, "a", "Sulfur content and cell voltage", x=-0.42)
    write_csv("fig6a_sulfur_content_slopes", ["level", "slope_mV_per_wt_percent", "ci95_low", "ci95_high", "p"],
              [("between publications", b["slope_mV_per_wt"], *b["ci95"], b.get("p")), ("within publications", w["slope_mV_per_wt"], *w["ci95"], w.get("p"))])

    bx = fig.add_subplot(gs[1])
    eff = A7["fig5b_class_effects"]["U0_1_mV"]
    sel = (("all", "All included fits"), ("without_poorly_identified_or_box_edge", "Restricted fits"), ("without_any_flag_except_misfit", "Strictest subset"))
    e = [eff[k]["effects_vs_carbonate"]["ether (dilute)"] for k, _ in sel]
    bx.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)))
    interval_rows(bx, [s[1] for s in sel], [x[0] for x in e], [x[1] for x in e], [x[2] for x in e], [BLUE] * 3, "{:+.0f}")
    bx.set_xlim(-50, 95); bx.set_xticks([-40, 0, 40, 80]); bx.set_xlabel("Difference in $U_1$ (mV)")
    title(bx, "b", "Dilute ether vs. carbonate", x=-0.42)
    write_csv("fig6b_ether_vs_carbonate_U1", ["selection_of_fits", "cells", "publications", "difference_mV", "ci95_low", "ci95_high", "p"],
              [(lab, eff[k]["cells"], eff[k]["publications"], *x) for (k, lab), x in zip(sel, e)])
    LOG["fig6"] = {"between": b, "within": w, "U1_ether_minus_carbonate_mV": {k: x for (k, _), x in zip(sel, e)}}
    save(fig, "fig6_sulfur_content_and_class")


# ------------------------------------------------------------------ Figure 7: registration and comparison of methods
def example_curves(cell="2019_Chen_9b09215_C1", ref_cycle=60, cycle=180):
    """Digitized discharge curves of the example, read from the database snapshot (not part of the repository)."""
    sp = os.environ.get("SPANDB")
    if not sp:
        return None
    sys.path.insert(0, str(REPO / "report/explore")); sys.path.insert(0, str(REPO / "scripts"))
    with plt.rc_context():                                # the analysis modules set their own plotting style on import
        import common as C
        import datasets as D
    T = C.tables(sp)
    K = [k for k in C.curves(sp, T) if k["cell"] == cell and k["direction"] == "discharge" and k["type"] == "cycling" and k["room_T"]]
    by = {k["cycle"]: k for k in K}
    r, n = by[float(ref_cycle)], by[float(cycle)]
    return r, n, D.register(r["q"], r["V"], n["q"], n["V"])


def fig7():
    if not os.environ.get("SPANDB") and not EMPTY_PANELS:
        print("fig7: SPANDB is not set; the stored figure is kept (--empty-panels draws panels b and c only)")
        return
    fig = plt.figure(figsize=(W, 2.35))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.3, 1, 1], wspace=0.42, left=0.07, right=0.985, top=0.82, bottom=0.21)
    ax = fig.add_subplot(gs[0]); out = {}
    exm = example_curves()
    if exm:
        r, n, g = exm
        s, dv = g["s"], g["dV_mV"] / 1e3
        o = np.argsort(r["q"]); qr, vr = np.asarray(r["q"])[o], np.asarray(r["V"])[o]
        o = np.argsort(n["q"]); qn, vn = np.asarray(n["q"])[o], np.asarray(n["V"])[o]
        ax.plot(qr, vr, color=INK, lw=1.3, label=f"Cycle {int(r['cycle'])}")
        ax.plot(s * qr, vr - dv, color=BLUE, lw=2.0, label=f"Adjusted cycle {int(r['cycle'])}")
        ax.plot(qn[::4], vn[::4], "o", color=RUST, ms=2.2, mew=0, label=f"Cycle {int(n['cycle'])}")
        ax.legend(loc="upper right", borderaxespad=0.0, handlelength=1.8)
        ax.set_xlim(0, 1.07 * qr[-1]); ax.set_ylim(0.9, 2.75)
        out["example"] = {"cell": r["cell"], "reference_cycle": r["cycle"], "cycle": n["cycle"], "s": s, "delta_mV": 1e3 * dv,
                          "rms_mV": g["rms_mV"], "x": g["x_delta"]}
    else:
        ax.text(0.5, 0.5, "needs the database snapshot\n(SPANDB)", transform=ax.transAxes, ha="center", va="center", color=SOFT)
        print("fig7a: SPANDB is not set; panel left empty")
    ax.set_xlabel("Discharge capacity (mAh g$^{-1}$)"); ax.set_ylabel("Cell voltage (V)")
    title(ax, "a", "Discharge curve alignment", x=-0.16)

    V = rows(RES / "a8_method_comparison.csv")
    if SAMPLE == "restricted":
        V = [v for v in V if v["in_restricted_sample"] == "True"]
    else:
        V = [v for v in V if v["registration_outcome"] != "no_overlap"]
    out.update({"sample": SAMPLE, "later_cycles": len(V), "cells": len({v["cell"] for v in V})})
    for j, (kx, ky, name, lim, ticks, letter) in enumerate((("s_model", "s_registration", "Capacity scale, $s$", (0.36, 1.25), [0.4, 0.8, 1.2], "b"),
                                                            ("dV_model_mV", "dV_registration_mV", "Voltage shift, δ (mV)", (-135, 395), [-100, 100, 300], "c"))):
        a, b = col(V, kx), col(V, ky)
        px = fig.add_subplot(gs[j + 1])
        px.plot(lim, lim, color=GREY, lw=0.8, ls=(0, (4, 3)))
        px.plot(a, b, "o", color=BLUE, ms=3.0, mew=0, alpha=0.65)
        rr = float(stats.pearsonr(a, b).statistic)
        px.text(0.06, 0.93, f"$r$ = {rr:.2f}", transform=px.transAxes, va="top", fontsize=7.6)
        px.set_xlim(lim); px.set_ylim(lim); px.set_xticks(ticks); px.set_yticks(ticks)
        px.set_xlabel("Continuum model"); px.set_ylabel("Registration")
        title(px, letter, name, x=-0.22)
        out[ky] = {"pearson": rr, "spearman": float(stats.spearmanr(a, b).statistic), "mean_difference": float(np.mean(b - a))}
    LOG["fig7"] = out
    save(fig, "fig7_registration")


# ------------------------------------------------------------------ Figure 8: capacity balance and voltage changes
def fig8():
    B = rows(RES / "a2_balance_series.csv")
    fig = plt.figure(figsize=(W, 2.45))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1, 0.95], wspace=0.5, left=0.115, right=0.985, top=0.82, bottom=0.21)
    ax = fig.add_subplot(gs[0])
    comps = (("F_obs", "Total loss", INK), ("F_scale", "Contraction", BLUE), ("F_cut", "Cut-off", RUST), ("r_bal", "Remainder", GREY))
    q = {k: 100 * np.percentile(col(B, k), [25, 50, 75]) for k, _, _ in comps}
    ax.axvline(0, color=GREY, lw=0.8, ls=":")
    interval_rows(ax, [c[1] for c in comps], [q[k][1] for k, _, _ in comps], [q[k][0] for k, _, _ in comps], [q[k][2] for k, _, _ in comps],
                  [c[2] for c in comps])
    ax.set_xlim(-5, 45); ax.set_xticks([0, 20, 40]); ax.set_xlabel("Reference capacity (%)")
    title(ax, "a", "Capacity balance", x=-0.42)

    bx = fig.add_subplot(gs[1])
    share = 100 * col(B, "share")
    bins = np.arange(10 * np.floor(share.min() / 10), 10 * np.ceil(share.max() / 10) + 10, 10)
    bx.hist(share, bins=bins, color=BLUE, ec="white", lw=0.4)
    med = float(np.median(share))
    bx.axvline(med, color=INK, lw=1.3, ls=(0, (3, 2)))
    bx.text(0.04, 0.93, f"Median {med:.0f}%", transform=bx.transAxes, va="top", fontsize=7.6)
    bx.set_xticks([0, 50, 100]); bx.set_yticks([0, 15, 30]); bx.set_xlabel("Share of observed loss (%)"); bx.set_ylabel("Number of series")
    title(bx, "b", "Contraction share", x=-0.22)

    cx = fig.add_subplot(gs[2])
    R = rows(TAB / "cycling_branch_changes.csv")
    dd, dc = col(R, "d_dis"), col(R, "d_chg")              # d_dis: decrease of the mean discharge voltage; d_chg: increase of the charge voltage
    dis, chg = -float(np.median(dd)), float(np.median(dc))
    cx.bar([0, 1], [dis, chg], 0.6, color=[BLUE, RUST])
    cx.axhline(0, color=INK, lw=0.7)
    cx.text(0, dis - 4, f"{dis:+.0f}".replace("-", "−"), ha="center", va="top", fontsize=8, fontweight="bold", color=BLUE)
    cx.text(1, chg + 4, f"{chg:+.0f}", ha="center", va="bottom", fontsize=8, fontweight="bold", color=RUST)
    cx.set_xticks([0, 1], ["Discharge", "Charge"]); cx.tick_params(axis="x", length=0); cx.spines["bottom"].set_visible(False)
    cx.set_ylim(-80, 100); cx.set_yticks([-60, 0, 60]); cx.set_ylabel("Median voltage change (mV)")
    title(cx, "c", "Voltage changes", x=-0.3)
    big = np.abs(dd) >= 20
    write_csv("fig8ab_capacity_balance", ["series_id", "publication", "reference_cycle", "last_cycle", "F_obs", "F_scale", "F_cut", "r_bal", "share_scale"],
              [(b["series_id"], b["paper"], b["ref_cycle"], b["cycle"], b["F_obs"], b["F_scale"], b["F_cut"], b["r_bal"], b["share"]) for b in B])
    write_csv("fig8c_branch_changes", ["cell", "publication", "reference_cycle", "cycle", "change_mean_discharge_voltage_mV", "change_mean_charge_voltage_mV"],
              [(r["cell"], r["paper"], r["ref"], r["cycle"], -num(r["d_dis"]), num(r["d_chg"])) for r in R])
    LOG["fig8"] = {"series": len(B), "publications": len({b["paper"] for b in B}), "components_percent_q25_med_q75": {k: [float(x) for x in v] for k, v in q.items()},
                   "share_median_percent": med, "share_above_100": int((share > 100).sum()), "share_below_0": int((share < 0).sum()),
                   "branch_cycles": len(R), "median_change_discharge_mV": dis, "median_change_charge_mV": chg,
                   "cycles_with_discharge_change_of_20mV": int(big.sum()), "of_these_opposite_directions": int((big & (dd * dc > 0)).sum())}
    save(fig, "fig8_capacity_balance")


# ------------------------------------------------------------------ Figure 9: capacity-scale loss by material and electrolyte
def fig9():
    S = rows(RES / "a3_series.csv")
    y = col(S, "s_loss_100")
    lab = np.array([r["label3"] for r in S]); cls = np.array([r["class"] for r in S])
    fd = A3["fade"]
    fig = plt.figure(figsize=(W, 4.75))
    gs = fig.add_gridspec(2, 2, wspace=0.52, hspace=0.62, left=0.155, right=0.97, top=0.91, bottom=0.085)

    def medians(ax, masks, labels, colors, name, letter, csvname):
        q = [np.percentile(y[m], [25, 50, 75]) for m in masks]
        ax.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)))
        interval_rows(ax, labels, [v[1] for v in q], [v[0] for v in q], [v[2] for v in q], colors)
        ax.set_xlim(-4, 36); ax.set_xticks([0, 10, 20, 30]); ax.set_xlabel("Capacity-scale loss (% per 100 cycles)")
        title(ax, letter, name, x=-0.42)
        write_csv(csvname, ["group", "series", "median_percent_per_100_cycles", "q25", "q75"],
                  [(l.replace("\n", " "), int(m.sum()), v[1], v[0], v[2]) for l, m, v in zip(labels, masks, q)])
        return {l: {"series": int(m.sum()), "median": float(v[1]), "q25": float(v[0]), "q75": float(v[2])} for l, m, v in zip(labels, masks, q)}

    a_out = medians(fig.add_subplot(gs[0, 0]), [lab == "not_reported", lab == "unmodified_stated", np.isin(lab, ["Se", "Te"]), lab == "other"],
                    ["Not specified", "Unmodified", "Se or Te", "Other modifiers"], [GREY, GREY, BLUE, BLUE], "SPAN modification", "a",
                    "fig9a_loss_by_modification")

    bx = fig.add_subplot(gs[0, 1])
    hz = [(h, fd["common_horizon"][str(h)]["modified"]) for h in (50, 100, 200)]
    # the stored difference is modified minus comparison group; the panel shows the reduction of the loss (sign reversed)
    red = [(-d["difference_of_medians"], -d["difference_ci95_publication_bootstrap"][1], -d["difference_ci95_publication_bootstrap"][0]) for _, d in hz]
    bx.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)))
    interval_rows(bx, [f"{h} cycles" for h, _ in hz], [r[0] for r in red], [r[1] for r in red], [r[2] for r in red], [BLUE] * 3)
    bx.set_xlim(-8, 8); bx.set_xticks([-8, -4, 0, 4, 8]); bx.set_xlabel("Reduction in loss (percentage points)")
    title(bx, "b", "Comparison at equal cycle counts", x=-0.42)
    write_csv("fig9b_loss_at_equal_cycles", ["cycles_after_reference", "series_modified", "series_comparison", "median_modified_percent", "median_comparison_percent",
                                             "reduction_points_comparison_minus_modified", "ci95_low", "ci95_high"],
              [(h, d["n"][0], d["n"][1], d["median"][0], d["median"][1], *r) for (h, d), r in zip(hz, red)])

    cx = fig.add_subplot(gs[1, 0])
    def cur(r):
        try:
            v = float(r["i_mA_g_modified"])
        except (TypeError, ValueError):
            return float("inf")
        return v if v == v else float("inf")
    # same order as Table S28 and companion/table_S28_modifier_pairs.csv
    pair_rows = sorted(A3["pairs_modified"]["rows"], key=lambda r: (r["paper"], r["modified_cell"], r["control_cell"], cur(r)))
    P = [(f"M{i + 1:02d}", p) for i, p in enumerate(pair_rows)]
    by = defaultdict(list)
    for k, p in P:
        by[p["paper"]].append((k, p))
    order = sorted(by, key=lambda k: np.median([100 * q["d_scale"] for _, q in by[k]]))
    for i, k in enumerate(order):
        for _, q in by[k]:
            explicit = q["control_label"] == "unmodified_stated"
            cx.plot(100 * q["d_scale"], i, "o", ms=4.6, mfc=BLUE if explicit else "white", mec=BLUE, mew=1.0)
    cx.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)))
    cx.set_yticks(range(len(order)), [f"{k.split('_')[1]} {k.split('_')[0]}" for k in order]); cx.tick_params(axis="y", length=0)
    cx.spines["left"].set_visible(False)
    cx.set_xlim(-12, 56); cx.set_xlabel("Difference in capacity scale (percentage points)")
    cx.legend(handles=[Line2D([], [], marker="o", ls="none", mfc=BLUE, mec=BLUE, ms=4.6, label="Unmodified"),
                       Line2D([], [], marker="o", ls="none", mfc="white", mec=BLUE, mew=1.0, ms=4.6, label="Not specified")],
              title="Control", loc="lower right", borderaxespad=0.2, alignment="left")
    title(cx, "c", "Matched pairs within studies", x=-0.42)
    write_csv("fig9c_modifier_pairs", ["pair", "publication", "control_status", "difference_in_capacity_scale_points_modified_minus_control"],
              [(k, p["paper"], "stated unmodified" if p["control_label"] == "unmodified_stated" else "unspecified", 100 * p["d_scale"]) for k, p in P])

    liquid_other = ~np.isin(cls, ["carbonate", "polymer / solid", "not reported"])
    d_out = medians(fig.add_subplot(gs[1, 1]), [cls == "carbonate", liquid_other, cls == "polymer / solid"],
                    ["Carbonate", "Other liquid", "Polymer or solid"], [BLUE] * 3, "Electrolyte class", "d", "fig9d_loss_by_electrolyte_class")
    LOG["fig9"] = {"series": len(S), "by_modification": a_out, "reduction_at_equal_cycles": {str(h): r for (h, _), r in zip(hz, red)},
                   "pairs": len(P), "publications_pairs": len(order),
                   "pairs_with_control_without_statement": int(sum(p["control_label"] != "unmodified_stated" for _, p in P)),
                   "by_electrolyte_class": d_out, "series_without_reported_electrolyte": int((cls == "not reported").sum())}
    save(fig, "fig9_capacity_scale_loss")


ALL = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5, "fig6": fig6, "fig7": fig7, "fig8": fig8, "fig9": fig9}

if __name__ == "__main__":
    args = sys.argv[1:]
    if "--empty-panels" in args:
        EMPTY_PANELS = True
        args.remove("--empty-panels")
    if "--comparison-sample" in args:
        i = args.index("--comparison-sample")
        SAMPLE = args[i + 1]
        assert SAMPLE in ("all", "restricted"), SAMPLE
        del args[i:i + 2]
    for name in (args or list(ALL)):
        ALL[name]()
    write_log()
