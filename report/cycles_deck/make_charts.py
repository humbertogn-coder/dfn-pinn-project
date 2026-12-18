"""Charts of the cycling-analysis deck "Li–SPAN from published curves: cycling analysis" (Claude Slides, 2026-11-26,
corrected 2026-11-27), in the style of the owner's AIMD/HAIR/kMC update (maroon and grey, light grid, value labels).
1 pt = 1 slide px (2x).  python report/cycles_deck/make_charts.py -> report/cycles_deck/figures/*.png, numbers.json

Version of 2026-11-27: rate fits with the room-temperature rule (results/lispan/spandb_v5_rt), the carbonate chart is
replaced by the comparison of the 42 network series with every series (c7), and four charts come from the model-free
analysis of report/explore (c6, c10-c13).  No SPAN-DB access is needed: the charts read the derived tables."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

D = Path(__file__).resolve().parent
OUT = D / "figures"
OUT.mkdir(exist_ok=True)
REPO = Path(__file__).resolve().parents[2]
MAR, MAR2, GRY, GRY2, DGRY, GRID, INK = "#5C0000", "#A33A3A", "#A6A6A6", "#D0D0D0", "#595959", "#E3E3E3", "#1A1A1A"
plt.rcParams.update({"font.family": "Carlito", "font.size": 24, "axes.edgecolor": "#BFBFBF", "axes.labelcolor": INK,
                     "xtick.color": DGRY, "ytick.color": DGRY, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 1.4, "xtick.major.width": 1.2, "ytick.major.width": 1.2, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 1.2, "axes.axisbelow": True, "legend.frameon": False,
                     "axes.titlesize": 24, "axes.titleweight": "bold", "axes.titlelocation": "left"})

CY = json.loads((REPO / "report/cycles/cycles_v5_all.json").read_text())
CYC_RUN = REPO / "results/lispan/cycles/spandb_v5_cycles_all"
RATE_RUN = REPO / "results/lispan/spandb_v5_rt"            # rate fits, room-temperature rule
ANALYSIS = REPO / "report/spandb/analysis_v5_rt"           # .json / .csv
EXP = REPO / "report/explore"                              # model-free analysis: tables/*.csv, *.json
NUM = {}


def fig(w, h, **kw):
    return plt.subplots(figsize=(w * 2 / 144, h * 2 / 144), dpi=144, **kw)


def save(f, name):
    f.savefig(OUT / f"{name}.png", dpi=144, transparent=False, facecolor="white")
    plt.close(f)
    print("chart", name)


# ---------------------------------------------------------------- C1 which curves: rate test of one cell
def rate_example():
    r = json.loads((RATE_RUN / "2019_Chen_088186_C2.json").read_text())
    f, ax = fig(990, 640)
    cols = {0.4: MAR, 2.0: "#C0504D", 1.0: "#9C9C9C", 4.0: "#5A5A5A"}
    h = []
    for c in r["curves"]:
        col = cols.get(round(c["i_sp"], 3), MAR)
        ax.plot(c["q"], c["V"], "o", ms=7, color=col, mew=0)
        ax.plot(c["q"], c["V_fit"], "-", color=INK, lw=2.2)
        h.append(Line2D([], [], marker="o", ls="", color=col, ms=10, label=c["label"].replace(" A g⁻¹", " A/g") + ": used to fit"))
    for p in r["predictions"]:
        if "q" not in p:
            continue
        col = cols.get(round(p["i_sp"], 3), GRY)
        ax.plot(p["q"], p["V_data"], "o", ms=7, color=col, mew=0)
        ax.plot(p["q"], p["V"], "--", color=INK, lw=2.2)
        h.append(Line2D([], [], marker="o", ls="", color=col, ms=10, label=p["label"].replace(" A g⁻¹", " A/g") + ": test"))
    h += [Line2D([], [], color=INK, lw=2.2, label="fit"), Line2D([], [], color=INK, lw=2.2, ls="--", label="prediction")]
    ax.set_xlabel("capacity [mAh/g S]")
    ax.set_ylabel("voltage [V]")
    ax.set_xlim(0, 1080)
    ax.legend(handles=h, loc="lower left", fontsize=20, ncol=2)
    f.tight_layout()
    save(f, "c1_rate_example")
    NUM["c1"] = {"rms_fit_mV": r["fit"]["rms_mV"],
                 "pred": {p["label"]: p.get("rms_mV") for p in r["predictions"]}}


# ---------------------------------------------------------------- C2 raw cycling curves of one series
def cycling_raw(cell="2021_Ma_129410_C1", i_sp=3.382):
    r = json.loads((CYC_RUN / f"{cell}.json").read_text())
    ser = next(s for s in r["series"] if abs(s["i_sp_A_g"] - i_sp) < 1e-3)
    cyc = ser["cycles"]
    f, ax = fig(1080, 640)
    cm = plt.get_cmap("Reds")
    for k, c in enumerate(cyc):
        col = cm(0.4 + 0.6 * k / max(len(cyc) - 1, 1))
        ax.plot(c["q"], c["V"], "-", color=col, lw=3.2, label=f"cycle {c['cycle']:g}")
    ax.set_xlabel("capacity [mAh/g S]")
    ax.set_ylabel("voltage [V]")
    ax.legend(loc="lower left", fontsize=22)
    f.tight_layout()
    save(f, "c2_cycling_raw")
    NUM["c2"] = {"cell": cell, "i_sp_mA_g": 1e3 * ser["i_sp_A_g"], "cycles": [c["cycle"] for c in cyc],
                 "q_end": [c["q_end"] for c in cyc]}


# ---------------------------------------------------------------- C3 one series: fits and the two numbers per cycle
def cycle_fit_example(cell="2019_Chen_088186_C1"):
    r = json.loads((CYC_RUN / f"{cell}.json").read_text())
    ser = r["series"][0]
    good = [c for c in ser["cycles"] if c["status"] in ("reference", "described")]
    f = plt.figure(figsize=(1040 * 2 / 144, 640 * 2 / 144), dpi=144)
    gs = f.add_gridspec(2, 2, width_ratios=[1.4, 1], hspace=0.16, wspace=0.34)
    a = f.add_subplot(gs[:, 0])
    cm = plt.get_cmap("Reds")
    ends = []
    for k, c in enumerate(good):
        col = cm(0.4 + 0.6 * k / max(len(good) - 1, 1))
        a.plot(c["q"], c["V"], "o", ms=5, color=col, mew=0)
        a.plot(c["q"], c["fits"]["scaled"]["V_fit"], "-", color=INK, lw=1.8)
        ends.append([c["V"][-1], c["q"][-1], c["cycle"]])
    ends.sort()
    for k in range(1, len(ends)):
        ends[k][0] = max(ends[k][0], ends[k - 1][0] + 0.045)
    for v, q, cy in ends:
        a.text(q + 18, v, f"{cy:g}", fontsize=20, color=DGRY, va="center")
    a.set_xlabel("capacity [mAh/g S]")
    a.set_ylabel("voltage [V]")
    a.set_xlim(0, 1180)
    cyv = [c["cycle"] for c in good]
    b1 = f.add_subplot(gs[0, 1])
    b2 = f.add_subplot(gs[1, 1], sharex=b1)
    b1.plot(cyv, [100 * c["fits"]["scaled"]["w_rel"] for c in good], "o-", color=MAR, lw=3, ms=11)
    b2.plot(cyv, [c["fits"]["scaled"]["dV_mV"] for c in good], "o-", color=DGRY, lw=3, ms=11)
    b1.set_ylabel("active S left [%]", fontsize=22)
    b2.set_ylabel("extra loss [mV]", fontsize=22)
    b1.set_ylim(70, 105)
    b2.set_ylim(-5, 55)
    b2.set_xlabel("cycle")
    plt.setp(b1.get_xticklabels(), visible=False)
    for bb in (b1, b2):
        bb.tick_params(labelsize=21)
    save(f, "c3_cycle_fit_example")
    NUM["c3"] = {"cycles": cyv, "w_rel": [c["fits"]["scaled"]["w_rel"] for c in good],
                 "dV": [c["fits"]["scaled"]["dV_mV"] for c in good], "rms": [c["fits"]["scaled"]["rms_mV"] for c in good]}


# ---------------------------------------------------------------- C4 known answer for the cycle fits
def known_truth():
    d = json.loads((REPO / "results/lispan/cycles/known_truth_cycles.json").read_text())
    f, axs = fig(1000, 560, ncols=2)
    xa, ya, xv, yv = [], [], [], []
    for r in d["results"]:
        for s in r["states"]:
            ft = s.get("fits", {}).get("scaled_f", {})
            if "w_rel" not in ft or s["k0_factor"] != 1.0:
                continue
            xa.append(100 * s["alpha"]); ya.append(100 * ft["w_rel"])
            xv.append(s["dV_true_mV"]); yv.append(ft["dV_mV"])
    axs[0].plot([55, 102], [55, 102], color=GRY, lw=2)
    axs[0].plot(xa, ya, "o", ms=12, color=MAR, mew=0, alpha=0.8)
    axs[1].plot([0, 260], [0, 260], color=GRY, lw=2)
    axs[1].plot(xv, yv, "o", ms=12, color=DGRY, mew=0, alpha=0.8)
    axs[0].set_xlabel("true active S left [%]"); axs[0].set_ylabel("found by the fit [%]")
    axs[1].set_xlabel("true extra loss [mV]"); axs[1].set_ylabel("found by the fit [mV]")
    axs[0].set_title("active sulfur"); axs[1].set_title("extra voltage loss")
    f.tight_layout()
    save(f, "c4_known_truth")
    NUM["c4"] = {"n": len(xa), "max_abs_w_err_pct": float(np.max(np.abs(np.array(ya) - np.array(xa)))),
                 "dV_ratio": [float(min(b / a for a, b in zip(xv, yv) if a > 0)), float(max(b / a for a, b in zip(xv, yv) if a > 0))]}


# ---------------------------------------------------------------- C5 every usable series of the network analysis
NAMED = {"2023_Wu_3c00815_C1": "Wu 2023 [5]", "2018_Yang_05014_C3": "Yang 2018 [6]", "2022_Shi_2c00448_C2": "Shi 2022 [7]"}


def all_series():
    U = [s for s in CY["series"] if s["usable"]]
    f, axs = fig(1000, 660, nrows=2, sharex=True)
    for s in sorted(U, key=lambda s: s["cell"] in NAMED):
        good = [x for x in s["rows"] if x["status"] in ("reference", "described")]
        cy = [x["cycle"] for x in good]
        named = s["cell"] in NAMED
        col, lw, al, z = (MAR, 3.2, 1.0, 3) if named else (GRY, 2.0, 0.9, 2)
        w = [100 * x["w_rel"] for x in good]
        dv = [x["dV_mV"] for x in good]
        axs[0].plot(cy, w, "-o", color=col, lw=lw, ms=6 if named else 5, alpha=al, zorder=z)
        axs[1].plot(cy, dv, "-o", color=col, lw=lw, ms=6 if named else 5, alpha=al, zorder=z)
        if named:
            top = s["cell"] != "2022_Shi_2c00448_C2"          # label the panel where the series stands out
            a, y = (axs[0], w[-1]) if top else (axs[1], dv[-1])
            a.annotate(NAMED[s["cell"]], (cy[-1], y), xytext=(10, 0), textcoords="offset points", fontsize=20,
                       color=MAR, va="center", fontweight="bold")
    for a in axs:
        a.set_xscale("log")
        a.set_xlim(1.7, 2600)
    axs[0].axhline(100, color=DGRY, lw=1.2)
    axs[1].axhline(0, color=DGRY, lw=1.2)
    axs[0].set_ylabel("active S left [%]")
    axs[1].set_ylabel("extra loss [mV]")
    axs[1].set_xlabel("cycle (starting at the reference cycle)")
    axs[0].legend(handles=[Line2D([], [], color=GRY, lw=3, label=f"each line: one series ({len(U)} series)"),
                           Line2D([], [], color=MAR, lw=3.2, label="series named in the text")],
                  loc="lower left", fontsize=21)
    f.tight_layout()
    save(f, "c5_all_series")
    NUM["c5"] = {"usable": len(U), "named": {NAMED[s["cell"]]: [(x["cycle"], x["w_rel"], x["dV_mV"]) for x in s["rows"]
                                                              if x["status"] in ("reference", "described")][-1]
                                             for s in U if s["cell"] in NAMED}}


# ---------------------------------------------------------------- C6 capacity left vs active material left (model-free)
def capacity_vs_material():
    L = pd.read_csv(EXP / "tables/cycling_last_cycle.csv")
    E = json.loads((EXP / "explore_spandb.json").read_text())["capacity_fade"]
    f, ax = fig(1080, 640)
    lo, hi = 25, 125
    ax.plot([lo, hi], [lo, hi], color=DGRY, lw=1.8)
    ax.plot(np.clip(100 * L.s, lo, hi), np.clip(100 * L.q_rel, lo, hi), "o", ms=10, color=MAR, mew=0, alpha=0.55)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("active material left [%]")
    ax.set_ylabel("capacity left, measured [%]")
    ax.text(hi - 2, lo + 3, "below the line:\ncapacity also lost to\nthe larger voltage loss", ha="right", va="bottom",
            fontsize=20, color=DGRY)
    ax.text(lo + 3, hi - 4, f"{len(L)} series, last cycle of each", ha="left", va="top", fontsize=21, color=INK)
    f.tight_layout()
    save(f, "c6_capacity_vs_material")
    sp = E["split_of_capacity_loss"]
    NUM["c6"] = {"series": len(L), "papers": int(L.paper.nunique()),
                 "share_material": sp["share_active_material_q25_med_q75"], "share_voltage": sp["share_voltage_loss_q25_med_q75"],
                 "series_with_10pct_loss": sp["series_with_10pct_loss"], "papers_10pct": sp["papers"]}


# ---------------------------------------------------------------- C7 the 42 network series against every series
def network_vs_all():
    R = json.loads((EXP / "robustness_cycles.json").read_text())
    U = [s for s in CY["series"] if s["usable"] and s["w_fade_per_100"] is not None]
    net = [(-100.0 * s["w_fade_per_100"], s["class"] == "carbonate") for s in U]
    M = pd.read_csv(EXP / "tables/cycling_model_free_ref10.csv")
    full = list(zip(M.s_loss_100, M["class"] == "carbonate"))
    pn = R["network_series"]["active_sulfur_loss_per_100"]
    pf = R["all_series_model_free"]["reference_from_cycle_10"]["active_material_loss_per_100"]
    f, axs = fig(1000, 640, ncols=2, sharey=True)
    rng = np.random.default_rng(3)
    lo, hi = -30, 62
    for a, data, st, lab in ((axs[0], net, pn, f"network: {len(net)} series,\n{pn['papers']} papers"),
                             (axs[1], full, pf, f"every series: {len(full)},\n{pf['papers']} papers")):
        for j, carb in enumerate((True, False)):
            v = np.array([x for x, c in data if c == carb])
            col = MAR if carb else GRY
            a.plot(j + rng.uniform(-0.2, 0.2, len(v)), np.clip(v, lo + 1.5, hi - 1.5), "o", ms=10 if len(v) < 40 else 7,
                   color=col, mew=0, alpha=0.85 if len(v) < 40 else 0.6)
            med = float(np.median(v))
            a.plot([j - 0.32, j + 0.32], [med, med], color=INK, lw=4, zorder=5)
            a.text(j + 0.36, med, f"{med:.1f}", va="center", fontsize=26, fontweight="bold", color=INK, zorder=6,
                   bbox=dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.85))
        p = st["p_paper"]
        a.set_title(lab, fontsize=22)
        a.text(0.5, -0.17, f"p = {p:.3f}" if p < 0.05 else f"p = {p:.2f}: no difference", transform=a.transAxes,
               ha="center", fontsize=22, color=DGRY)
        a.set_xticks([0, 1], ["carbonate", "other"])
        a.tick_params(axis="x", length=0, labelsize=23)
        a.set_xlim(-0.55, 1.8)
        a.grid(axis="x", visible=False)
    axs[0].set_ylim(lo, hi)
    axs[0].set_ylabel("active material lost\nper 100 cycles [%]", fontsize=22)
    f.tight_layout(rect=(0, 0.05, 1, 1))
    save(f, "c7_network_vs_all")
    NUM["c7"] = {"network": {k: pn[k] for k in ("n_carbonate", "n_other", "papers", "median_carbonate", "median_other",
                                                "p_series", "p_paper", "p_permutation_papers")},
                 "all": {k: pf[k] for k in ("n_carbonate", "n_other", "papers", "median_carbonate", "median_other",
                                            "p_series", "p_paper", "p_permutation_papers")},
                 "clipped_all": int(sum((x < lo) or (x > hi) for x, _ in full))}


# ---------------------------------------------------------------- C8 geometry: known-answer errors v4 vs v5
def geometry():
    d = json.loads((REPO / "results/lispan/geometry/known_truth_v5_0.2+2.json").read_text())
    acc = {}
    for r in d["results"]:
        for vn, ft in r.get("fits", {}).items():
            if ft.get("same_as"):
                ft = r["fits"][ft["same_as"]]
            if "err" not in ft:
                continue
            e = ft["err"]
            u1 = e["d"]; u2 = u1 + e["dU0_2"]; u3 = u2 + e["dU0_3rel2"]
            acc.setdefault(vn, []).append((u1, u2, u3))
    rms = {vn: np.sqrt((np.array(v) ** 2).mean(0)) for vn, v in acc.items()}
    f, ax = fig(990, 600)
    x = np.arange(3)
    for k, (vn, col, lab) in enumerate((("v4", GRY, "old network: one fixed cell"),
                                         ("v5_true", MAR, "new network: each cell's geometry"))):
        xs = x + (-0.2 if k == 0 else 0.2)
        ax.bar(xs, rms[vn], width=0.38, color=col, label=lab)
        for xi, v in zip(xs, rms[vn]):
            ax.text(xi, v + 1.0, f"{v:.1f}", ha="center", va="bottom", fontsize=23, color=INK)
    ax.set_xticks(x, ["step 1", "step 2", "step 3"])
    ax.tick_params(axis="x", length=0, labelsize=24)
    ax.set_ylabel("error of the potential [mV]")
    ax.set_ylim(0, 60)
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper left", fontsize=22)
    f.tight_layout()
    save(f, "c8_geometry")
    NUM["c8"] = {k: v.tolist() for k, v in rms.items()}


# ---------------------------------------------------------------- C9 same electrode, different electrolyte
# (He 2022, shown in the version of 2026-11-26, is not a pair of described cells with the room-temperature rule)
PAIRS = [("Wu 2023b", "C1", "C2", "Wu 2023 [5]: + Li₂Se additive"),
         ("Chen 2024", "C2", "C1", "Chen 2024 [9]: LHCE instead of HCE"),
         ("Guo 2023", "C1", "C4", "Guo 2024 [11]: + two additives"),
         ("Chen 2019", "C1", "C2", "Chen 2019 [3]: carbonate instead of ether"),
         ("Qin 2024", "C2", "C3", "Qin 2024 [12]: + ionic-liquid additive"),
         ("Chen 2018", "C2", "C1", "Chen 2018 [8]: LiFSI instead of LiPF₆")]


def pairs():
    an = json.loads(ANALYSIS.with_suffix(".json").read_text())
    rows = []
    for name, a, b, lab in PAIRS:
        for p in an["D_pairs"]:
            ca, cb = p["a"].rsplit("_", 1)[1], p["b"].rsplit("_", 1)[1]
            if p["paper_name"] != name or {ca, cb} != {a, b}:
                continue
            sign = 1 if (ca, cb) == (a, b) else -1
            dz = p["diffs"]["Z_fit_ohm_cm2"]
            rows.append((lab, sign * dz["diff"], dz["sd"]))
    rows.sort(key=lambda r: r[1])
    f, ax = fig(1000, 640)
    y = np.arange(len(rows))[::-1]
    for yi, (lab, v, sd) in zip(y, rows):
        ax.barh(yi, v, height=0.62, color=MAR)
        ax.plot([v - 2 * sd, v + 2 * sd], [yi, yi], color=INK, lw=2)
        ax.text(v - 2 * sd - 4, yi, f"{v:.0f}", va="center", ha="right", fontsize=23, color=INK, fontweight="bold")
    ax.set_yticks(y, [r[0] for r in rows])
    ax.tick_params(axis="y", length=0, labelsize=21)
    ax.axvline(0, color=INK, lw=1.6)
    ax.set_xlim(-210, 15)
    ax.set_xlabel("change in cell resistance [Ω cm²]")
    ax.grid(axis="y", visible=False)
    f.tight_layout()
    save(f, "c9_pairs")
    NUM["c9"] = rows


# ---------------------------------------------------------------- C10 model-free registration against the network
def register_vs_network():
    T = pd.read_csv(EXP / "tables/register_vs_network.csv")
    f, axs = fig(1000, 560, ncols=2)
    axs[0].plot([35, 118], [35, 118], color=GRY, lw=2)
    axs[0].plot(100 * T.w_rel, 100 * T.s, "o", ms=11, color=MAR, mew=0, alpha=0.7)
    axs[0].set_xlim(35, 118)
    axs[0].set_ylim(35, 118)
    lo, hi = -120, 380
    axs[1].plot([lo, hi], [lo, hi], color=GRY, lw=2)
    axs[1].plot(T.dV_net, T.dV_reg, "o", ms=11, color=DGRY, mew=0, alpha=0.7)
    axs[1].set_xlim(lo, hi)
    axs[1].set_ylim(lo, hi)
    axs[0].set_xlabel("network fit [%]")
    axs[0].set_ylabel("without a model [%]")
    axs[1].set_xlabel("network fit [mV]")
    axs[1].set_ylabel("without a model [mV]")
    axs[0].set_title("active material left")
    axs[1].set_title("extra voltage loss")
    f.tight_layout()
    save(f, "c10_register_vs_network")
    NUM["c10"] = {"cycles": len(T), "cells": int(T.cell.nunique()),
                  "r_material": float(np.corrcoef(T.w_rel, T.s)[0, 1]), "r_voltage": float(np.corrcoef(T.dV_net, T.dV_reg)[0, 1]),
                  "median_abs_diff_material": float((T.w_rel - T.s).abs().median()),
                  "median_abs_diff_voltage_mV": float((T.dV_net - T.dV_reg).abs().median())}


# ---------------------------------------------------------------- C11 charge curves: polarization and resistance
def charge_curves():
    B = pd.read_csv(EXP / "tables/cycling_branch_changes.csv")
    R = pd.read_csv(EXP / "tables/rate_test_branches.csv")
    A = pd.read_csv(ANALYSIS.with_suffix(".csv"))
    A = A[(A.room_temperature.astype(str) == "True") & (A.anode_reference == "Li")]
    M = R.merge(A[["cell", "Z_cell_ohm_cm2", "described", "good"]], on="cell").dropna(subset=["R_charge_ohm_cm2", "Z_cell_ohm_cm2"])
    n_all, rho_all = len(M), float(M[["Z_cell_ohm_cm2", "R_charge_ohm_cm2"]].corr(method="spearman").iloc[0, 1])
    M = M[M.R_charge_ohm_cm2 > 0]                     # log axis; the rank correlations use every cell
    desc = M.described.astype(str) == "True"
    f, axs = fig(1000, 600, ncols=2)
    a = axs[0]
    lo, hi = -160, 360
    a.axhspan(0, hi, xmin=(0 - lo) / (hi - lo), xmax=1, color="#F3E9E9", zorder=0)
    a.axhline(0, color=DGRY, lw=1.2)
    a.axvline(0, color=DGRY, lw=1.2)
    a.plot(np.clip(B.d_dis, lo, hi), np.clip(B.d_chg, lo, hi), "o", ms=7, color=MAR, mew=0, alpha=0.45)
    a.set_xlim(lo, hi)
    a.set_ylim(lo, hi)
    a.set_xlabel("discharge voltage lost [mV]")
    a.set_ylabel("charge voltage gained [mV]")
    a.set_title("cycling: both branches")
    a.text(hi - 8, hi - 12, "the two branches\nmove apart", ha="right", va="top", fontsize=20, color=MAR, fontweight="bold")
    b = axs[1]
    zf = np.clip(M.Z_cell_ohm_cm2, 1.0, None)          # fitted values below 1 are drawn at 1
    b.plot([1, 2000], [1, 2000], color=GRY, lw=2)
    b.plot(M.R_charge_ohm_cm2[~desc], zf[~desc], "o", ms=10, color=GRY, mew=0, label="other fitted cells")
    b.plot(M.R_charge_ohm_cm2[desc], zf[desc], "o", ms=11, color=MAR, mew=0, alpha=0.9, label="described cells")
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xlim(4, 2000)
    b.set_ylim(0.7, 2000)
    b.set_xlabel("from the charge curves [Ω cm²]")
    b.set_ylabel("fitted on discharge [Ω cm²]")
    b.set_title("resistance")
    b.legend(loc="upper left", fontsize=19, handletextpad=0.2, borderaxespad=0.2)
    f.tight_layout()
    save(f, "c11_charge_curves")
    big = B[(B.d_dis.abs() >= 20)]
    NUM["c11"] = {"later_cycles": len(B), "changes_20mV": len(big), "opposite": int(((big.d_dis * big.d_chg) > 0).sum()),
                  "cells_resistance": n_all, "cells_drawn": len(M), "described": int(desc.sum()),
                  "spearman_described": float(M[desc][["Z_cell_ohm_cm2", "R_charge_ohm_cm2"]].corr(method="spearman").iloc[0, 1]),
                  "spearman_all": rho_all, "drawn_at_1": int((M.Z_cell_ohm_cm2 < 1).sum())}


# ---------------------------------------------------------------- C12 modified against unmodified SPAN
def doped():
    M = pd.read_csv(EXP / "tables/cycling_model_free_ref10.csv")
    P = pd.read_csv(EXP / "tables/cycling_pairs_within_paper.csv")
    P = P[(P.kind == "material") & ((P.dopant_better == "none") != (P.dopant_worse == "none"))].copy()
    P["gain"] = np.where(P.dopant_worse == "none", 1.0, -1.0) * 100 * P.gap_material     # doped minus undoped
    P = P.sort_values("gain", ascending=False)
    f, axs = fig(1000, 620, ncols=2, gridspec_kw={"width_ratios": [1, 1.05]})
    a = axs[0]
    rng = np.random.default_rng(5)
    lo, hi = -30, 62
    for j, dop in enumerate((True, False)):
        v = M[(M.dopant != "none") == dop].s_loss_100.values
        col = MAR if dop else GRY
        a.plot(j + rng.uniform(-0.2, 0.2, len(v)), np.clip(v, lo + 1.5, hi - 1.5), "o", ms=7, color=col, mew=0, alpha=0.6)
        med = float(np.median(v))
        a.plot([j - 0.32, j + 0.32], [med, med], color=INK, lw=4, zorder=5)
        a.text(j + 0.36, med, f"{med:.1f}", va="center", fontsize=26, fontweight="bold", color=INK, zorder=6,
               bbox=dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.85))
    a.set_xticks([0, 1], ["modified", "unmodified"])
    a.tick_params(axis="x", length=0, labelsize=23)
    a.set_xlim(-0.55, 1.8)
    a.set_ylim(lo, hi)
    a.grid(axis="x", visible=False)
    a.set_title("active material lost\nper 100 cycles [%]", fontsize=22)
    b = axs[1]
    y = np.arange(len(P))[::-1]
    b.barh(y, P.gain, height=0.62, color=MAR)
    for yi, v in zip(y, P.gain):
        b.text(v + 0.8 if v >= 0 else v - 0.8, yi, "0" if abs(v) < 0.5 else f"{v:+.0f}", va="center",
               ha="left" if v >= 0 else "right", fontsize=21, color=INK)
    b.axvline(0, color=INK, lw=1.6)
    b.set_yticks([])
    b.set_xlim(min(-6.0, float(P.gain.min()) - 6), float(P.gain.max()) + 8)
    b.grid(axis="y", visible=False)
    b.set_title("same paper: modified minus unmodified,\nactive material kept [points]", fontsize=22)
    b.set_ylabel(f"{len(P)} pairs of cells", fontsize=22)
    f.tight_layout()
    save(f, "c12_doped")
    NUM["c12"] = {"n_doped": int((M.dopant != "none").sum()), "n_undoped": int((M.dopant == "none").sum()),
                  "median_doped": float(M[M.dopant != "none"].s_loss_100.median()),
                  "median_undoped": float(M[M.dopant == "none"].s_loss_100.median()),
                  "pairs": len(P), "papers": int(P.paper.nunique()), "gains_points": [float(x) for x in P.gain]}


# ---------------------------------------------------------------- C13 potential against sulfur content
def sulfur_content():
    P = pd.read_csv(EXP / "tables/midpoint_all_tests.csv").dropna(subset=["s_frac"])
    E = json.loads((EXP / "explore_spandb.json").read_text())["midpoint_potential"]["all_tests_cycles_5_to_50"]
    f, ax = fig(1080, 640)
    und = P.dopant == "none"
    ax.plot(100 * P.s_frac[und], P.midpoint_V[und], "o", ms=9, color=GRY, mew=0, alpha=0.8, label="unmodified SPAN")
    ax.plot(100 * P.s_frac[~und], P.midpoint_V[~und], "o", ms=9, color=MAR, mew=0, alpha=0.7, label="SPAN with dopant or additive")
    edges = [0, 35, 40, 45, 50, 100]
    xs, ys = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        g = P[(100 * P.s_frac > lo) & (100 * P.s_frac <= hi)]
        xs.append(float(100 * g.s_frac.median()))
        ys.append(float(g.midpoint_V.median()))
    ax.plot(xs, ys, "-s", color=INK, lw=3, ms=13, label="median of each range", zorder=5)
    ax.set_xlim(5, 72)
    ax.set_ylim(1.62, 2.32)
    ax.set_xlabel("sulfur content of the SPAN [wt %]")
    ax.set_ylabel("midpoint potential [V]")
    ax.legend(loc="upper left", fontsize=21)
    f.tight_layout()
    save(f, "c13_sulfur_content")
    mm = E["midpoint_V_vs_s_frac"]["mixed"]
    NUM["c13"] = {"cells": len(P), "papers": int(P.paper.nunique()), "bin_medians_V": ys, "bin_x": xs,
                  "slope_mV_per_wtpct": mm["slope"] / 100, "ci95": [c / 100 for c in mm["ci95"]], "p": mm["p"],
                  "outside_axes": int(((100 * P.s_frac < 5) | (100 * P.s_frac > 72) | (P.midpoint_V < 1.62) | (P.midpoint_V > 2.32)).sum())}


if __name__ == "__main__":
    rate_example()
    cycling_raw()
    cycle_fit_example()
    known_truth()
    all_series()
    capacity_vs_material()
    network_vs_all()
    geometry()
    pairs()
    register_vs_network()
    charge_curves()
    doped()
    sulfur_content()
    (D / "numbers.json").write_text(json.dumps(NUM, indent=1, default=float))
    print(json.dumps(NUM, indent=1, default=float)[:3000])
