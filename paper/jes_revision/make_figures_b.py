"""Figures 5-8 of the JES revision (imported by make_figures.py)."""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np
from matplotlib.lines import Line2D
from scipy import stats

from figlib import (BLUE, GREEN, GREY, GRID, INK, LOG, ORANGE, PURPLE, REPO, RES, SKY, SOFT, VERM, W1, W2, col, jload, num,
                    panel, plt, rows, save, strip)

A2 = jload(RES / "a2_registration.json")
A3 = jload(RES / "a3_statistics.json")
TAB = REPO / "report/explore/tables"
FITS = {r["cell"]: r for r in rows(REPO / "report/spandb/analysis_v5_rt.csv")}


def pfmt(p):
    return "p < 0.001" if p < 0.001 else (f"p = {p:.4f}" if p < 0.01 else f"p = {p:.2f}")


# ------------------------------------------------------------------ Figure 5: apparent potentials
def fig5():
    M = [r for r in rows(TAB / "midpoint_all_tests.csv") if np.isfinite(num(r["s_frac"]))]
    S = 100 * col(M, "s_frac"); V = col(M, "midpoint_V")
    paper = np.array([r["paper"] for r in M])
    sc = A3["sulfur_content"]
    fig = plt.figure(figsize=(W2, 2.75))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1], wspace=0.3, left=0.085, right=0.99, top=0.92, bottom=0.16)
    ax = fig.add_subplot(gs[0])
    ylo = 1.70
    below = V < ylo
    ax.plot(S[~below], V[~below], "o", ms=2.6, color=GREY, mew=0, alpha=0.55, zorder=2)
    ax.plot(S[below], np.full(below.sum(), ylo + 0.008), "v", ms=3.2, color=GREY, mew=0, zorder=2)
    n_multi = 0
    for p in np.unique(paper):
        m = (paper == p)
        if m.sum() >= 2 and np.ptp(S[m]) >= 1.0:
            o = np.argsort(S[m])
            ax.plot(S[m][o], np.maximum(V[m][o], ylo + 0.008), "-", color=BLUE, lw=0.55, alpha=0.75, zorder=3)
            n_multi += 1
    edges = [0, 35, 40, 45, 50, 100]
    xs, ys = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (S >= a) & (S < b)
        if m.sum() >= 5:
            xs.append(np.median(S[m])); ys.append(np.median(V[m]))
    ax.plot(xs, ys, "s", color=INK, ms=4.2, mfc="white", mew=0.9, zorder=5)
    x0 = float(np.mean(S)); y0 = float(np.median(V))
    xx = np.array([28, 58])
    ax.plot(xx, y0 + 1e-3 * sc["between_publication"]["slope_mV_per_wt"] * (xx - x0), color=INK, lw=1.0, ls=(0, (4, 2)), zorder=4)
    ax.set_xlim(5, 72); ax.set_ylim(ylo, 2.32)
    ax.set_xlabel("sulfur content of the SPAN material (wt %)")
    ax.set_ylabel("V$_{mid}$ = ½ ($\\bar{V}_{ch}$ + $\\bar{V}_{dis}$) (V)")
    b, w = sc["between_publication"], sc["within_publication"]
    ax.legend(handles=[Line2D([], [], marker="o", ls="none", color=GREY, ms=3, label=f"one cell (n = {len(M)}, {sc['publications']} publications)"),
                       Line2D([], [], marker="s", ls="none", color=INK, mfc="white", ms=4, label="median of a sulfur-content range"),
                       Line2D([], [], color=INK, lw=1.0, ls=(0, (4, 2)),
                              label=f"between publications: {b['slope_mV_per_wt']:+.1f} mV per wt % ({b['ci95'][0]:.1f} to {b['ci95'][1]:.1f})"),
                       Line2D([], [], color=BLUE, lw=0.8,
                              label=f"within one publication (n = {n_multi}): {w['slope_mV_per_wt']:+.1f} ({w['ci95'][0]:.1f} to {w['ci95'][1]:.1f})".replace("-", "−"))],
              loc="upper left", borderaxespad=0.0, handlelength=2.0)
    ax.text(0.99, 0.02, f"▼ {int(below.sum())} cells below {ylo:.2f} V", transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=SOFT)
    panel(ax, "a", x=-0.10)

    bx = fig.add_subplot(gs[1])
    classes = [("carbonate", "carbonate"), ("ether (dilute)", "dilute\nether"), ("LHCE", "LHCE"), ("other liquid", "other\nliquid")]
    des = [r for r in FITS.values() if r["described"] == "True"]
    out = {}
    for j, (c, lab) in enumerate(classes):
        u = np.array([num(r["U0_1_mV"]) for r in des if r["class"] == c]) / 1e3
        strip(bx, j, u, width=0.16, seed=j, marker="o" if j == 0 else ("^" if j == 1 else "s"), color=BLUE if j == 1 else GREY, ms=3.2, mew=0, alpha=0.8)
        bx.plot([j - 0.26, j + 0.26], [np.median(u)] * 2, color=INK, lw=1.2)
        bx.text(j, 1.925, f"n = {len(u)}", ha="center", fontsize=6.3, color=SOFT)
        out[c] = {"n": int(len(u)), "median_V": float(np.median(u))}
    bx.set_xticks(range(len(classes)), [c[1] for c in classes])
    bx.tick_params(axis="x", length=0)
    bx.set_xlim(-0.6, len(classes) - 0.4); bx.set_ylim(1.90, 2.42)
    bx.set_ylabel("effective step-1 potential U$_1$ (V)")
    eff = jload(REPO / "report/findings_deck/numbers.json")["class_effects"]["U0_1_mV:ether (dilute)"]
    bx.annotate(f"{eff[0]:+.0f} mV ({eff[1]:.0f} to {eff[2]:.0f})\nvs carbonate, {pfmt(eff[3])}", (1, 2.36), ha="center", va="center", fontsize=6.3)
    panel(bx, "b", x=-0.17)
    LOG["fig5"] = {"cells": int(len(M)), "below_axis": int(below.sum()), "publications_with_lines": n_multi, "between": b, "within": w,
                   "U1_by_class": out, "U1_ether_vs_carbonate_mV": eff}
    save(fig, "fig5_apparent_potentials")


# ------------------------------------------------------------------ Figure 6: registration and cross-check
def example_curves(cell="2019_Chen_9b09215_C1", ref_cycle=60, cycle=180):
    """Digitized discharge curves of the example, read from the database snapshot (not stored in the repository)."""
    sp = os.environ.get("SPANDB")
    if not sp:
        raise SystemExit("Figure 6 needs the SPANDB environment variable (database snapshot) for the example curves")
    sys.path.insert(0, str(REPO / "report/explore")); sys.path.insert(0, str(REPO / "scripts"))
    with plt.rc_context():                                # the analysis modules set their own plotting style on import
        import common as C
        import datasets as D
    T = C.tables(sp)
    K = [k for k in C.curves(sp, T) if k["cell"] == cell and k["direction"] == "discharge" and k["type"] == "cycling" and k["room_T"]]
    by = {k["cycle"]: k for k in K}
    r, n = by[float(ref_cycle)], by[float(cycle)]
    g = D.register(r["q"], r["V"], n["q"], n["V"])
    return r, n, g


def fig6():
    r, n, g = example_curves()
    s, d, x = g["s"], g["dV_mV"] / 1e3, g["x_delta"]
    o = np.argsort(r["q"]); qr, vr = np.asarray(r["q"])[o], np.asarray(r["V"])[o]
    o = np.argsort(n["q"]); qn, vn = np.asarray(n["q"])[o], np.asarray(n["V"])[o]
    Qr, Qn, vend = qr[-1], qn[-1], vn[-1]
    fig = plt.figure(figsize=(W2, 3.05))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.5, 1, 1], height_ratios=[1, 0.5], wspace=0.5, hspace=0.12,
                          left=0.07, right=0.99, top=0.93, bottom=0.14)
    ax = fig.add_subplot(gs[:, 0])
    ax.plot(qr, vr, "-", color=INK, lw=1.1, label=f"reference (cycle {int(r['cycle'])}), V$_{{ref}}$(q)")
    ax.plot(qn, vn, "o", color=ORANGE, ms=2.2, mew=0, label=f"cycle {int(n['cycle'])}, V$_n$(q)")
    ax.plot(s * qr, vr, color=BLUE, lw=0.9, ls=(0, (4, 2)), label=f"V$_{{ref}}$(q/s), s = {s:.2f}")
    ax.plot(s * qr, vr - d, color=BLUE, lw=1.2, label=f"V$_{{ref}}$(q/s) − δ, δ = {1e3 * d:.0f} mV")
    ax.axhline(vend, color=SOFT, lw=0.5, ls=":")
    ax.text(0.02 * Qr, vend - 0.02, "end voltage of the later curve", fontsize=6, color=SOFT, va="top")
    ax.plot([Qr, Qr], [0.80, vr[-1]], color=INK, lw=0.5, ls=":")
    ax.plot([Qn, Qn], [0.80, vn[-1]], color=ORANGE, lw=0.7, ls=":")
    ax.text(Qr, 0.87, "Q$_{ref}$ ", ha="right", fontsize=6.5, color=INK)
    ax.text(Qn, 0.87, "Q$_n$ ≈ s x Q$_{ref}$ ", ha="right", fontsize=6.5, color=ORANGE)
    qa = 0.80 * Qr
    va = float(np.interp(qa, qr, vr))
    ax.annotate("", xy=(s * qa, va), xytext=(qa, va), arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.8))
    ax.text(0.5 * (1 + s) * qa, va - 0.03, "× s", ha="center", va="top", fontsize=6.8, color=BLUE)
    qb = 0.42 * s * Qr
    vb = float(np.interp(qb / s, qr, vr))
    ax.annotate("δ", xy=(qb, vb - d / 2), xytext=(qb - 0.16 * Qr, vb - d / 2 - 0.22), fontsize=7.5, color=BLUE, ha="center",
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6))
    ax.plot([qb, qb], [vb - d, vb], color=BLUE, lw=1.6, solid_capstyle="butt")
    ax.set_xlim(0, 1.04 * Qr); ax.set_ylim(0.80, 3.05)
    ax.set_xlabel("discharge capacity (mAh g$^{-1}$, basis of the source)")
    ax.set_ylabel("cell voltage (V)")
    ax.legend(loc="upper right", borderaxespad=0.0, handlelength=2.0)
    panel(ax, "a", x=-0.11, y=1.0)

    V = rows(TAB / "register_vs_network.csv")
    cells = np.array([v["cell"] for v in V])
    out = {"example": {"cell": r["cell"], "ref_cycle": r["cycle"], "cycle": n["cycle"], "s": s, "delta_mV": 1e3 * d, "x": x, "rms_mV": g["rms_mV"],
                       "Q_n_over_Q_ref": float(Qn / Qr)}}
    for j, (kx, ky, lab, lim, unit, letter) in enumerate((("w_rel", "s", "capacity scale s", (0.35, 1.35), "", "b"),
                                                          ("dV_net", "dV_reg", "voltage translation δ (mV)", (-90, 330), " mV", "c"))):
        a, b = col(V, kx), col(V, ky)
        px = fig.add_subplot(gs[0, j + 1]); dx = fig.add_subplot(gs[1, j + 1])
        px.plot(lim, lim, color=INK, lw=0.6, ls=(0, (4, 3)))
        px.plot(a, b, "o", color=BLUE, ms=2.6, mew=0, alpha=0.6)
        px.set_xlim(lim); px.set_ylim(lim); px.set_aspect("equal", adjustable="box")
        px.set_ylabel("registration")
        px.set_title(lab, fontsize=7.5, pad=3)
        plt.setp(px.get_xticklabels(), visible=False)
        diff, mean = b - a, 0.5 * (a + b)
        dx.axhline(0, color=INK, lw=0.6, ls=(0, (4, 3)))
        dx.plot(mean, diff, "o", color=BLUE, ms=2.2, mew=0, alpha=0.6)
        md, lo, hi = float(np.mean(diff)), *np.percentile(diff, [2.5, 97.5])
        dx.axhline(md, color=VERM, lw=0.8)
        for v in (lo, hi):
            dx.axhline(v, color=VERM, lw=0.6, ls=":")
        dx.set_xlim(lim)
        dx.set_xlabel("mean of both methods" + (" (mV)" if j else ""))
        dx.set_ylabel("difference" + (" (mV)" if j else ""))
        rr = stats.pearsonr(a, b).statistic; rs = stats.spearmanr(a, b).statistic
        px.text(0.04, 0.96, f"n = {len(a)} cycles\n{len(set(cells))} cells\nr = {rr:.2f}", transform=px.transAxes, va="top", fontsize=6.3)
        panel(px, letter, x=-0.22, y=1.0)
        out[ky] = {"n": int(len(a)), "cells": int(len(set(cells))), "pearson": float(rr), "spearman": float(rs), "mean_difference": md,
                   "median_difference": float(np.median(diff)), "central_95pct_of_differences": [float(lo), float(hi)]}
    LOG["fig6"] = out
    save(fig, "fig6_registration")


# ------------------------------------------------------------------ Figure 7: capacity balance and branch movement
def fig7():
    B = rows(RES / "a2_balance_series.csv")
    fig = plt.figure(figsize=(W2, 2.7))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1, 1.1], wspace=0.42, left=0.075, right=0.985, top=0.93, bottom=0.21)
    ax = fig.add_subplot(gs[0])
    comps = (("F_obs", "observed\nloss", INK, "o"), ("F_scale", "scale\n1 − s", BLUE, "s"), ("F_cut", "cut-off\ns (1 − x)", ORANGE, "^"),
             ("r_bal", "remainder", GREY, "D"))
    out = {}
    for j, (k, lab, colr, mk) in enumerate(comps):
        y = col(B, k)
        strip(ax, j, y, width=0.2, seed=j, marker=mk, color=colr, ms=2.2, mew=0, alpha=0.45)
        q = np.percentile(y, [25, 50, 75])
        ax.plot([j - 0.3, j + 0.3], [q[1]] * 2, color=INK, lw=1.3, zorder=5)
        ax.plot([j, j], [q[0], q[2]], color=INK, lw=0.8, zorder=5)
        out[k] = [float(v) for v in q]
    ax.axhline(0, color=INK, lw=0.5)
    ax.set_xticks(range(4), [c[1] for c in comps], fontsize=6.5)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("fraction of the reference capacity")
    ax.set_xlim(-0.55, 3.55)
    ax.text(0.98, 0.97, f"n = {len(B)} series\n{len({b['paper'] for b in B})} publications", transform=ax.transAxes, ha="right", va="top", fontsize=6.3)
    panel(ax, "a", x=-0.15)

    bx = fig.add_subplot(gs[1])
    share = col(B, "share")
    bins = np.arange(np.floor(share.min() * 10) / 10, np.ceil(share.max() * 10) / 10 + 0.1, 0.1)
    bx.hist(share, bins=bins, color=BLUE, alpha=0.85, ec="white", lw=0.3)
    q = np.percentile(share, [25, 50, 75])
    bx.axvline(q[1], color=INK, lw=1.0)
    bx.axvline(1.0, color=SOFT, lw=0.6, ls=":")
    bx.set_xlabel("share of the loss assigned to the\ncapacity scale, (1 − s) / F$_{obs}$")
    bx.set_ylabel("number of series")
    bx.text(0.03, 0.97, f"median {q[1]:.2f}\nIQR {q[0]:.2f}–{q[2]:.2f}\n{int((share > 1).sum())} above 1\n{int((share < 0).sum())} below 0",
            transform=bx.transAxes, va="top", fontsize=6.3)
    panel(bx, "b", x=-0.17)

    cx = fig.add_subplot(gs[2])
    R = rows(TAB / "cycling_branch_changes.csv")
    dd, dc = col(R, "d_dis"), col(R, "d_chg")
    big = np.abs(dd) >= 20
    apart = (dd * dc > 0)
    lim = 320
    cx.axhline(0, color=INK, lw=0.5); cx.axvline(0, color=INK, lw=0.5)
    cx.fill_between([0, lim], 0, lim, color=BLUE, alpha=0.07, lw=0)
    cx.axvspan(-20, 20, color=GREY, alpha=0.18, lw=0)
    inside = (np.abs(dd) <= lim) & (np.abs(dc) <= lim)
    cx.plot(dd[inside & apart], dc[inside & apart], "o", color=BLUE, ms=2.2, mew=0, alpha=0.55)
    cx.plot(dd[inside & ~apart], dc[inside & ~apart], "x", color=VERM, ms=2.6, mew=0.7, alpha=0.9)
    cx.set_xlim(-lim * 0.62, lim); cx.set_ylim(-lim * 0.62, lim)
    cx.set_xlabel("decrease of $\\bar{V}_{dis}$ (mV)")
    cx.set_ylabel("increase of $\\bar{V}_{ch}$ (mV)")
    n_big, n_op = int(big.sum()), int((big & apart).sum())
    panel(cx, "c", x=-0.17)
    LOG["fig7"] = {"series": len(B), "components_q25_med_q75": out, "share_q": [float(v) for v in q], "share_above_1": int((share > 1).sum()),
                   "branch_cycles": len(R), "branch_big": n_big, "branch_opposite": n_op, "branch_outside_axes": int((~inside).sum())}
    save(fig, "fig7_capacity_balance")


# ------------------------------------------------------------------ Figure 8: associations with the capacity-scale loss
def fig8():
    S = rows(RES / "a3_series.csv")
    y = col(S, "s_loss_100")
    lab = np.array([r["label3"] for r in S]); cls = np.array([r["class"] for r in S]); paper = np.array([r["paper"] for r in S])
    fd = A3["fade"]
    fig = plt.figure(figsize=(W2, 3.0))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.45, 0.95, 1.1], wspace=0.48, left=0.075, right=0.99, top=0.92, bottom=0.2)

    def group_strip(ax, masks, labels, colors, markers):
        for j, (m, l, colr, mk) in enumerate(zip(masks, labels, colors, markers)):
            strip(ax, j, y[m], width=0.24, seed=j, marker=mk, color=colr, ms=2.1, mew=0, alpha=0.4)
            pm = [np.median(y[m & (paper == p)]) for p in np.unique(paper[m])]
            strip(ax, j, pm, width=0.12, seed=10 + j, marker=mk, mfc="none", mec=colr, ms=3.4, mew=0.7)
            ax.plot([j - 0.34, j + 0.34], [np.median(y[m])] * 2, color=INK, lw=1.4, zorder=6)
            ax.text(j, -0.13, f"{int(m.sum())} / {len(pm)}", ha="center", va="top", fontsize=6.2, color=SOFT, transform=ax.get_xaxis_transform())
        ax.axhline(0, color=INK, lw=0.5)
        ax.set_yscale("symlog", linthresh=10, linscale=1.0)
        ax.set_ylim(-80, 900)
        ax.set_yticks([-50, -10, -5, 0, 5, 10, 20, 50, 100, 200], ["−50", "−10", "−5", "0", "5", "10", "20", "50", "100", "200"])
        ax.set_xticks(range(len(labels)), labels, fontsize=6.4)
        ax.tick_params(axis="x", length=0)
        ax.set_xlim(-0.6, len(labels) - 0.4)

    ax = fig.add_subplot(gs[0])
    masks = [lab == "not_reported", lab == "unmodified_stated", np.isin(lab, ["Se", "Te"]), lab == "other"]
    group_strip(ax, masks, ["not\nreported", "stated\nunmodified", "Se or Te", "other\nmodifier"], [GREY, GREY, BLUE, BLUE], ["o", "s", "^", "D"])
    ax.set_ylabel("capacity-scale loss (% of s per 100 cycles)")
    mv = fd["modified_vs_rest"]
    ax.plot([-0.4, 1.4], [230, 230], color=INK, lw=0.6); ax.plot([1.6, 3.4], [230, 230], color=INK, lw=0.6)
    ax.text(0.5, 245, f"no reported modifier\nmedian {mv['median'][1]:.1f}", ha="center", va="bottom", fontsize=6.2)
    ax.text(2.5, 245, f"modified SPAN\nmedian {mv['median'][0]:.1f}", ha="center", va="bottom", fontsize=6.2)
    panel(ax, "a", x=-0.11, y=1.03)

    bx = fig.add_subplot(gs[1])
    P = A3["pairs_modified"]["rows"]
    by = defaultdict(list)
    for p in P:
        by[p["paper"]].append(p)
    order = sorted(by, key=lambda k: np.median([100 * q["d_scale"] for q in by[k]]))
    mk = {"Se": "^", "Te": "v", "other": "D"}
    for i, k in enumerate(order):
        for q in by[k]:
            explicit = q["control_label"] == "unmodified_stated"      # filled: control stated to be unmodified; open: no statement
            bx.plot(100 * q["d_scale"], i, mk[q["modifier"]], color=BLUE, ms=3.6, mew=0 if explicit else 0.8,
                    mfc=BLUE if explicit else "white", mec=BLUE, alpha=0.9)
        if len(by[k]) > 1:
            bx.plot(np.median([100 * q["d_scale"] for q in by[k]]), i, "|", color=INK, ms=7, mew=1.0)
    bx.axvline(0, color=INK, lw=0.6)
    bx.set_yticks(range(len(order)), [f"{k.split('_')[1]} {k.split('_')[0]}" for k in order], fontsize=6.0)
    bx.tick_params(axis="y", length=0)
    bx.set_xlabel("s(modified) − s(control),\nlast common cycle (% points)")
    pm = A3["pairs_modified"]
    bx.set_title(f"{pm['pairs']} pairs in {pm['publications']} publications", fontsize=6.6, pad=4)
    bx.legend(handles=[Line2D([], [], marker="^", ls="none", color=BLUE, ms=3.6, label="Se"), Line2D([], [], marker="v", ls="none", color=BLUE, ms=3.6, label="Te"),
                       Line2D([], [], marker="D", ls="none", color=BLUE, ms=3.4, label="other modifier"),
                       Line2D([], [], marker="o", ls="none", mfc="white", mec=BLUE, mew=0.8, ms=3.4, label="control without\nstatement")],
              loc="lower right", borderaxespad=0.1, handletextpad=0.1, fontsize=5.8)
    bx.set_xlim(-12, 62)
    panel(bx, "b", x=-0.36, y=1.03)

    cx = fig.add_subplot(gs[2])
    liquid_other = ~np.isin(cls, ["carbonate", "polymer / solid", "not reported"])
    masks = [cls == "carbonate", liquid_other, cls == "polymer / solid"]
    group_strip(cx, masks, ["carbonate", "other\nliquid", "polymer\nor solid"], [GREY, ORANGE, PURPLE], ["o", "s", "D"])
    cv = fd["carbonate_vs_other"]
    cx.set_ylabel("capacity-scale loss (% of s per 100 cycles)")
    panel(cx, "c", x=-0.19, y=1.03)
    LOG["fig8"] = {"series": len(S), "range": [float(y.min()), float(y.max())], "medians_by_label": {k: float(np.median(y[m])) for k, m in
                   zip(("not_reported", "unmodified_stated", "Se_Te", "other"), [lab == "not_reported", lab == "unmodified_stated", np.isin(lab, ["Se", "Te"]), lab == "other"])},
                   "pairs": len(P), "publications_pairs": len(order),
                   "pairs_with_control_without_statement": int(sum(q["control_label"] != "unmodified_stated" for q in P)),
                   "class_medians": {"carbonate": float(np.median(y[cls == "carbonate"])), "other_liquid": float(np.median(y[liquid_other])),
                                     "polymer_solid": float(np.median(y[cls == "polymer / solid"]))},
                   "class_n": [int(m.sum()) for m in masks]}
    save(fig, "fig8_associations")
