"""Charts of the findings deck (Claude Slides "Li–SPAN findings: network v5 and cycling", 2026-11-23, corrected
2026-11-27; network v5 results, Texas A&M look of the group deck). 1 pt = 1 slide px (2x).
python report/findings_deck/make_charts.py -> figures/*.png, numbers.json

Version of 2026-11-27: rate fits with the room-temperature rule and lithium-reference cells only
(report/spandb/analysis_v5_rt), the He 2022 pair is gone, the synthesis-temperature chart is replaced by the model-free
potential against sulfur content (f5_sulfur_content) and the carbonate chart by the fade comparison over every series
(f7_fade), both from report/explore.  figures/f5_synthesis.png and f7_carbonate.png belong to the first version.
"""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

D = Path(__file__).resolve().parent
OUT = D / "figures"
OUT.mkdir(exist_ok=True)
REPO = Path(__file__).resolve().parents[2]
M, M2, MT, G, GL, GL2, INK, SOFT, B = "#500000", "#9a4a4a", "#ead6d6", "#707373", "#f2f0ea", "#d6d3c4", "#1f1f1f", "#4a4a4a", "#2f5d8a"
CLASS_COL = {"carbonate": B, "ether (dilute)": "#c26a2d", "LHCE": "#2e8b6e", "polymer / solid": "#6a4fb3"}
plt.rcParams.update({"font.family": "Inter", "font.size": 22, "axes.edgecolor": G, "axes.labelcolor": INK, "xtick.color": SOFT,
                     "ytick.color": SOFT, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 1.5,
                     "xtick.major.width": 1.5, "ytick.major.width": 1.5, "axes.titleweight": "bold", "axes.titlesize": 23,
                     "axes.titlelocation": "left", "axes.titlecolor": INK, "legend.frameon": False})

AN = json.loads((REPO / "report/spandb/analysis_v5_rt.json").read_text())
ROWS = [r for r in csv.DictReader(open(REPO / "report/spandb/analysis_v5_rt.csv", encoding="utf-8"))
        if r["room_temperature"] == "True" and r["anode_reference"] == "Li"]      # the cells of the statistics
CY = json.loads((REPO / "report/cycles/cycles_v5_all.json").read_text())
EXP = REPO / "report/explore"
RATE_RUN = REPO / "results/lispan/spandb_v5_rt"


def fig(w, h, **kw):
    return plt.subplots(figsize=(w * 2 / 144, h * 2 / 144), dpi=144, **kw)


def save(f, name):
    f.savefig(OUT / f"{name}.png", dpi=144, transparent=True)
    plt.close(f)
    print("chart", name)


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


# ------------------------------------------------------------------ F1 known truth: v4 vs v5
def known_truth():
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
    f, ax = fig(900, 540)
    labels = ["step 1 potential", "step 2 potential", "step 3 potential"]
    y = np.arange(3)[::-1]
    for k, (vn, col, lab) in enumerate((("v4", "#b8b4a8", "network v4: one fixed test cell"),
                                         ("v5_true", M, "network v5: each cell's geometry"))):
        vals = rms[vn]
        ax.barh(y + (0.2 if k == 0 else -0.2), vals, height=0.36, color=col, label=lab)
        for yi, v in zip(y, vals):
            ax.text(v + 1.0, yi + (0.2 if k == 0 else -0.2), f"{v:.1f} mV", va="center", fontsize=21,
                    color=INK, fontweight="bold" if k == 1 else "normal")
    ax.set_yticks(y, labels)
    ax.tick_params(axis="y", length=0, labelsize=22)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 62)
    ax.set_xlabel("error of the fitted value (rms, 20 simulated cells with known answer)")
    ax.legend(loc="upper right", fontsize=20)
    f.tight_layout()
    save(f, "f1_known_truth")
    return rms


# ------------------------------------------------------------------ F2 described share vs loading
def loading():
    L = [(fnum(r["loading_S_mg_cm2"]), r["described"] == "True", r["good"] == "True") for r in ROWS]
    L = [x for x in L if x[0] is not None]
    q = np.percentile([x[0] for x in L], [25, 50, 75])
    edges = [0.0, *q, 99.0]
    labs, desc, good, n = [], [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = [x for x in L if lo <= x[0] < hi]
        n.append(len(s)); desc.append(np.mean([x[1] for x in s])); good.append(np.mean([x[2] for x in s]))
    labs = [f"< {q[0]:.2f}", f"{q[0]:.2f}–{q[1]:.2f}", f"{q[1]:.2f}–{q[2]:.2f}", f"> {q[2]:.2f}"]
    f, ax = fig(900, 540)
    x = np.arange(4)
    ax.bar(x, [100 * g for g in good], width=0.62, color=MT, label="fit within 25 mV")
    ax.bar(x, [100 * v for v in desc], width=0.62, color=M, label="well described (fit and blind predictions)")
    for xi, v, ni, g in zip(x, desc, n, good):
        ax.text(xi, 100 * v / 2, f"{100 * v:.0f} %", ha="center", va="center", fontsize=24, fontweight="bold", color="white")
        ax.text(xi, 100 * g + 2, f"{ni} cells", ha="center", va="bottom", fontsize=19, color=SOFT)
    ax.set_xticks(x, labs)
    ax.set_xlabel("sulfur loading [mg S/cm²] (quartiles of the fitted cells)")
    ax.set_ylabel("share of cells")
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 25, 50, 75, 100], ["0", "25 %", "50 %", "75 %", "100 %"])
    ax.legend(loc="upper right", fontsize=19)
    f.tight_layout()
    save(f, "f2_loading")
    return {"edges": q.tolist(), "n": n, "described": desc, "good": good}


# ------------------------------------------------------------------ F3 class effects (mixed models)
def class_effects():
    P = AN["B_params_by_class"]["params"]
    rows = ["other liquid", "LHCE", "ether (dilute)"]            # bottom to top, the same rows in both panels
    f, axs = fig(1000, 540, ncols=2, sharey=True)
    out = {}
    for a, key, lab, unit in ((axs[0], "U0_1_mV", "step 1 potential vs carbonate", "mV"),
                              (axs[1], "Z_cell_ohm_cm2", "cell resistance vs carbonate", "Ω cm²")):
        eff = P[key]["mixed"]["effects"]
        for i, c in enumerate(rows):
            if c not in eff:
                a.text(0.22, i, "too few cells", transform=a.get_yaxis_transform(), fontsize=18, color=SOFT, va="center",
                       fontstyle="italic")
                continue
            e, lo, hi, p = eff[c]
            sig = p < 0.05
            col = CLASS_COL.get(c, G) if sig else "#a8a59b"
            a.plot([lo, hi], [i, i], color=col, lw=4, solid_capstyle="round")
            a.plot(e, i, "o", ms=15, color=col, mec="white", mew=2)
            ptxt = "< 0.001" if p < 0.001 else (f"{p:.3f}" if p < 0.01 else f"{p:.2f}")
            a.annotate(f"{e:+.0f} {unit}  (p {ptxt})", (e, i), xytext=(0, 20), textcoords="offset points", ha="center",
                       fontsize=18, color=INK if sig else SOFT, fontweight="bold" if sig else "normal",
                       bbox=dict(fc="white", ec="none", pad=1.5))
            out[f"{key}:{c}"] = [e, lo, hi, p]
        a.axvline(0, color=INK, lw=1.8, ls=(0, (6, 5)))
        a.tick_params(axis="y", length=0, labelsize=20)
        a.spines["left"].set_visible(False)
        a.set_title(lab, fontsize=21)
        a.set_xlabel(unit)
    axs[0].set_yticks(range(len(rows)), ["other liquid", "LHCE", "dilute ether"])
    axs[0].set_ylim(-0.6, len(rows) - 0.4)
    f.tight_layout()
    save(f, "f3_class_effects")
    return out


# ------------------------------------------------------------------ F4 within-paper contrasts (resistance)
PAIRS = [  # (paper_name, a, b, label: what B is relative to A); diff = B - A
    ("Wu 2023b", "C1", "C2", "Wu 2023 · + Li₂Se additive (ether)"),
    ("Chen 2024", "C2", "C1", "Chen 2024 · LHCE instead of HCE"),
    ("Guo 2023", "C1", "C4", "Guo 2023 · + 2-FP / LiDFBOP (carbonate)"),
    ("Chen 2019", "C1", "C2", "Chen 2019 · carbonate instead of ether"),
    ("Qin 2024", "C2", "C3", "Qin 2024 · + ionic-liquid additive (LHCE)"),
    ("Chen 2018", "C2", "C1", "Chen 2018 · LiFSI instead of LiPF₆ (EMC:FEC)"),
]


def pairs():
    rows = []
    for name, a, b, lab in PAIRS:
        for p in AN["D_pairs"]:
            if p["paper_name"] != name:
                continue
            ca, cb = p["a"].rsplit("_", 1)[1], p["b"].rsplit("_", 1)[1]
            if {ca, cb} != {a, b}:
                continue
            dz = p["diffs"]["Z_fit_ohm_cm2"]
            sign = 1 if (ca, cb) == (a, b) else -1
            du2 = p["diffs"]["U0_2_mV"]
            rows.append((lab, sign * dz["diff"], dz["sd"], sign * du2["diff"], du2["sd"]))
    rows.sort(key=lambda r: r[1])
    f, ax = fig(1000, 560)
    y = np.arange(len(rows))[::-1]
    for yi, (lab, v, sd, _, _) in zip(y, rows):
        ax.barh(yi, v, height=0.6, color=M if v < 0 else B)
        ax.plot([v - 1.96 * sd, v + 1.96 * sd], [yi, yi], color=INK, lw=2.2)
        ax.text(v - 1.96 * sd - 4 if v < 0 else v + 1.96 * sd + 4, yi, f"{v:+.0f}", va="center",
                ha="right" if v < 0 else "left", fontsize=20, fontweight="bold", color=INK)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.tick_params(axis="y", length=0, labelsize=18)
    ax.spines["left"].set_visible(False)
    ax.axvline(0, color=INK, lw=1.8)
    ax.set_xlim(-215, 60)
    ax.set_xlabel("change in cell resistance [Ω cm²] (bar ± 2 sd)")
    f.tight_layout()
    save(f, "f4_pairs")
    return rows


# ------------------------------------------------------------------ F5 model-free potential against sulfur content
def sulfur_content():
    P = pd.read_csv(EXP / "tables/midpoint_all_tests.csv").dropna(subset=["s_frac"])
    E = json.loads((EXP / "explore_spandb.json").read_text())["midpoint_potential"]["all_tests_cycles_5_to_50"]
    f, ax = fig(900, 540)
    und = P.dopant == "none"
    ax.plot(100 * P.s_frac[und], P.midpoint_V[und], "o", ms=8, color="#a8a59b", mew=0, alpha=0.85, label="unmodified SPAN")
    ax.plot(100 * P.s_frac[~und], P.midpoint_V[~und], "o", ms=8, color=M, mew=0, alpha=0.7, label="SPAN with dopant or additive")
    edges = [0, 35, 40, 45, 50, 100]
    xs, ys = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        g = P[(100 * P.s_frac > lo) & (100 * P.s_frac <= hi)]
        xs.append(float(100 * g.s_frac.median()))
        ys.append(float(g.midpoint_V.median()))
    ax.plot(xs, ys, "-s", color=INK, lw=3, ms=12, label="median of each range", zorder=5)
    ax.set_xlim(5, 72)
    ax.set_ylim(1.62, 2.32)
    ax.set_xlabel("sulfur content of the SPAN [wt %]")
    ax.set_ylabel("midpoint potential [V]")
    ax.legend(loc="upper left", fontsize=19)
    f.tight_layout()
    save(f, "f5_sulfur_content")
    rb = E["robustness_of_the_S_content_trend"]
    return {"cells": len(P), "papers": int(P.paper.nunique()), "bin_medians_V": ys, "all": rb["all"], "undoped": rb["undoped"],
            "within_paper": rb["within_paper"],
            "outside_axes": int(((100 * P.s_frac < 5) | (100 * P.s_frac > 72) | (P.midpoint_V < 1.62) | (P.midpoint_V > 2.32)).sum())}


# ------------------------------------------------------------------ F6 one cycling series
def cycle_example(cell="2019_Chen_088186_C1"):
    r = json.loads((REPO / f"results/lispan/cycles/spandb_v5_cycles_all/{cell}.json").read_text())
    ser = r["series"][0]
    f = plt.figure(figsize=(1040 * 2 / 144, 560 * 2 / 144), dpi=144)
    gs = f.add_gridspec(2, 2, width_ratios=[1.35, 1], hspace=0.12, wspace=0.32)
    a = f.add_subplot(gs[:, 0])
    good = [c for c in ser["cycles"] if c["status"] in ("reference", "described")]
    cm = plt.get_cmap("Reds")
    ends = []
    for k, c in enumerate(good):
        col = cm(0.35 + 0.6 * k / max(len(good) - 1, 1))
        a.plot(c["q"], c["V"], "o", ms=4, color=col, mew=0)
        a.plot(c["q"], c["fits"]["scaled"]["V_fit"], "-", color=INK, lw=1.6)
        ends.append([c["V"][-1], c["q"][-1], c["cycle"]])
    ends.sort()
    for k in range(1, len(ends)):                       # keep the cycle labels apart
        ends[k][0] = max(ends[k][0], ends[k - 1][0] + 0.04)
    for v, q, cyc_ in ends:
        a.text(q + 15, v, f"{cyc_:g}", fontsize=17, color=SOFT, va="center")
    a.set_xlabel("capacity [mAh/g S]")
    a.set_ylabel("voltage [V]")
    a.set_title("discharge at cycles 100–800 (dots) and fits", fontsize=19)
    cy = [c["cycle"] for c in good]
    b1 = f.add_subplot(gs[0, 1]); b2 = f.add_subplot(gs[1, 1], sharex=b1)
    b1.plot(cy, [c["fits"]["scaled"]["w_rel"] for c in good], "o-", color=M, lw=3, ms=10)
    b2.plot(cy, [c["fits"]["scaled"]["dV_mV"] for c in good], "o-", color=B, lw=3, ms=10)
    b1.set_ylabel("active S left"); b2.set_ylabel("dV [mV]")
    b1.set_ylim(0.7, 1.05); b2.set_ylim(-5, 55)
    b2.set_xlabel("cycle")
    plt.setp(b1.get_xticklabels(), visible=False)
    for bb in (b1, b2):
        bb.tick_params(labelsize=18)
    save(f, "f6_cycle_example")


# ------------------------------------------------------------------ F7 fade over every series: material modifier and electrolyte
def fade():
    T = pd.read_csv(EXP / "tables/cycling_model_free_ref10.csv")
    R = json.loads((EXP / "robustness_cycles.json").read_text())["all_series_model_free"]["reference_from_cycle_10"]
    E = json.loads((EXP / "explore_spandb.json").read_text())["fade_predictors"]
    pd_ = next(x for x in E["screen"] if x["outcome"] == "s_loss_100" and x["predictor"] == "doped")["p"]
    pc = R["active_material_loss_per_100"]["p_paper"]
    f, axs = fig(1000, 540, ncols=2, sharey=True)
    rng = np.random.default_rng(4)
    lo, hi = -30, 62
    groups = ((axs[0], "modified SPAN against unmodified",
               (("modified", T.dopant != "none", M), ("unmodified", T.dopant == "none", "#a8a59b")), pd_),
              (axs[1], "carbonate against other electrolytes",
               (("carbonate", T["class"] == "carbonate", B), ("other", T["class"] != "carbonate", "#a8a59b")), pc))
    out = {}
    for a, title, grp, p in groups:
        for j, (lab, sel, col) in enumerate(grp):
            v = T.s_loss_100[sel].values
            a.plot(j + rng.uniform(-0.2, 0.2, len(v)), np.clip(v, lo + 1.5, hi - 1.5), "o", ms=7, color=col, mew=0, alpha=0.6)
            med = float(np.median(v))
            a.plot([j - 0.32, j + 0.32], [med, med], color=INK, lw=3.5, zorder=5)
            a.text(j + 0.36, med, f"{med:.1f}", va="center", fontsize=23, fontweight="bold", color=INK, zorder=6,
                   bbox=dict(fc="white", ec="none", pad=1.5, alpha=0.85))
            out[lab] = {"n": int(len(v)), "median": med}
        a.text(0.97, 0.04, f"p = {p:.3f}" if p < 0.05 else f"p = {p:.2f} (no difference)", transform=a.transAxes, ha="right",
               va="bottom", fontsize=20, color=M if p < 0.05 else SOFT, fontweight="bold" if p < 0.05 else "normal")
        a.axhline(0, color=G, lw=1.2)
        a.set_xticks([0, 1], [f"{g[0]}\n({int(g[1].sum())} series)" for g in grp])
        a.tick_params(axis="x", length=0, labelsize=19)
        a.set_xlim(-0.55, 1.8)
        a.set_title(title, fontsize=20)
    axs[0].set_ylim(lo, hi)
    axs[0].set_ylabel("active material lost per 100 cycles [%]", fontsize=20)
    f.tight_layout()
    save(f, "f7_fade")
    out.update({"series": int(len(T)), "papers": int(T.paper.nunique()), "p_doped": pd_, "p_carbonate_paper": pc,
                "clipped": int(((T.s_loss_100 < lo) | (T.s_loss_100 > hi)).sum())})
    return out


# ------------------------------------------------------------------ A1 network error vs transport load
def theta():
    design = json.loads((REPO / "configs/lispan_geo_design_v5.json").read_text())
    cases = {c["id"]: c for c in design["eval_cases"]}
    m = json.loads((REPO / "results/lispan_geo_runs/geo_v5_warm_s0/best_metrics.json").read_text())
    th_db = []
    used = {r["cell"] for r in ROWS}
    for fpath in RATE_RUN.glob("2*.json"):
        r = json.loads(fpath.read_text())
        if r.get("status") == "fitted" and r["cell"] in used and r["fit"].get("transport_load_A_m"):
            th_db.append(max(r["fit"]["transport_load_A_m"]))
    f, ax = fig(900, 520)
    lo, med, hi = np.percentile(th_db, [10, 50, 90])
    ax.axvspan(lo, hi, color="#f2c400", alpha=0.25, lw=0)
    ax.axvline(med, color="#9a7a00", lw=2, ls="--")
    ax.text(med * 1.08, 30, "SPAN-DB cells\n(10–90 %, median)", fontsize=17, color="#6b5500", va="top")
    x = [cases[c]["theta_A_m"] for c in cases]
    y = [max(m[f"V_rmse_out_mV@{c}"], 0.03) for c in cases]
    ax.plot(x, y, "o", ms=8, color=M, alpha=0.8, mew=0)
    ax.axhline(2, color=B, lw=1.5, ls=":")
    ax.text(1.3e-5, 2.3, "2 mV", fontsize=17, color=B)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("transport load of the cell, I·L / porosity^1.5 [A/m]")
    ax.set_ylabel("network vs full model [mV]")
    f.tight_layout()
    save(f, "a1_theta")
    return {"n_db": len(th_db), "p10_50_90": [lo, med, hi], "frac_below_0.006": float(np.mean(np.array(th_db) <= 0.006))}


# ------------------------------------------------------------------ A2 known truth for the cycle fits
def cycles_truth():
    d = json.loads((REPO / "results/lispan/cycles/known_truth_cycles.json").read_text())
    f, axs = fig(1000, 500, ncols=2)
    for r in d["results"]:
        for s in r["states"]:
            ft = s.get("fits", {}).get("scaled_f", {})
            if "w_rel" not in ft or s["k0_factor"] != 1.0:
                continue
            axs[0].plot(s["alpha"], ft["w_rel"], "o", ms=9, color=M, alpha=0.7, mew=0)
            axs[1].plot(s["dV_true_mV"], ft["dV_mV"], "o", ms=9, color=B, alpha=0.7, mew=0)
    axs[0].plot([0.55, 1.02], [0.55, 1.02], color=G, lw=1.5)
    axs[1].plot([0, 260], [0, 260], color=G, lw=1.5)
    axs[0].set_xlabel("true active sulfur left"); axs[0].set_ylabel("recovered")
    axs[1].set_xlabel("true polarization growth [mV]"); axs[1].set_ylabel("recovered [mV]")
    axs[0].set_title("active sulfur", fontsize=20); axs[1].set_title("polarization", fontsize=20)
    f.tight_layout()
    save(f, "a2_cycles_truth")


if __name__ == "__main__":
    out = {"known_truth": {k: v.tolist() for k, v in known_truth().items()}, "loading": loading()}
    out["class_effects"] = class_effects()
    out["pairs"] = pairs()
    out["sulfur_content"] = sulfur_content()
    cycle_example()
    out["fade"] = fade()
    out["theta"] = theta()
    cycles_truth()
    (D / "numbers.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))
