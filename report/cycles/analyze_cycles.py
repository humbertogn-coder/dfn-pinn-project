"""Analysis and figures of the per-cycle fits (scripts/lispan_spandb_cycles.py; docs/SPANDB_CYCLES.md).

    python report/cycles/analyze_cycles.py --run results/lispan/cycles/spandb_v5_cycles --mode scaled

Per series (one cell, one test, one current): cycles, reference cycle (lowest >= 2), and at every cycle the fitted
w_S / w_S,ref (active sulfur left), the polarization growth dV = -(d - d_ref) [mV], the measured capacity retention
q_end / q_end,ref, the misfit; the '+k0' variant (k0_1 free) and whether it is supported by the data (misfit at least
KIN_GAIN lower and k0_1 moved by more than KIN_MIN).  Trends per 100 cycles: least-squares slopes of w_rel and dV over
the non-activation cycles.

Outputs: report/cycles/cycles_<tag>.json, cycles_<tag>.csv; report/cycles/figures/cyc_overview_<tag>.png,
cyc_examples_<tag>.png and (with --known-truth) cyc_known_truth.png.
"""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIG = HERE / "figures"
INK, INK2, GRID = "#1B2A3A", "#52514E", "#E4E2DC"
BLUE, ORANGE, AQUA, VIOLET, GREY = "#2A78D6", "#EB6834", "#1BAF7A", "#6250D6", "#9A988F"
CLASS_COL = {"carbonate": BLUE, "ether (dilute)": ORANGE, "LHCE": AQUA, "polymer / solid": VIOLET}
plt.rcParams.update({"font.size": 12, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "axes.spines.top": False,
                     "axes.spines.right": False, "text.color": INK})
MISFIT_OK = 25.0          # mV: same threshold as the rate fits ("good")
KIN_GAIN = 0.75           # +k0 supported: misfit <= 0.75 x the two-parameter misfit ...
KIN_MIN = 0.10            # ... and |ln k0_rel| > 0.1
MIN_SPAN = 20             # cycles: trends per 100 cycles only over a span of at least this many cycles


def slope_per_100(cyc, y):
    cyc, y = np.asarray(cyc, float), np.asarray(y, float)
    ok = np.isfinite(y)
    if ok.sum() < 2 or np.ptp(cyc[ok]) < MIN_SPAN:
        return None
    return 100.0 * float(np.polyfit(cyc[ok], y[ok], 1)[0])


def series_table(run, mode, classes, described=None):
    """One row per series; cycle statuses and changes come from scripts/lispan_spandb_cycles.py reference_and_changes
    (reference = first well-described cycle >= 2)."""
    out = []
    for f in sorted(Path(run).glob("*.json")):
        if f.name.startswith("summary"):
            continue
        r = json.loads(f.read_text())
        if r.get("status") != "fitted":
            continue
        cls = classes.get(r["cell"], r["electrolyte_family"])
        for s in r["series"]:
            cyc = s["cycles"]
            ref = next((c for c in cyc if c.get("status") == "reference"), None)
            rows = []
            for c in cyc:
                ft, fk = c["fits"].get(mode, {}), c["fits"].get(mode + "+k0", {})
                row = {"cycle": c["cycle"], "status": c.get("status"), "q_end": c["q_end"],
                       "q_rel": c["q_end"] / ref["q_end"] if ref else None}
                if "w_S" in ft:
                    row.update({"w_S": ft["w_S"], "rms_mV": ft["rms_mV"], "flags": ft["flags"], "T_max": ft["T_max"],
                                "transport_load_A_m": ft.get("transport_load_A_m")})
                if "w_rel" in ft:
                    row.update({"w_rel": ft["w_rel"], "dV_mV": ft["dV_mV"], "dZ_ohm_cm2": ft.get("dZ_ohm_cm2")})
                if "w_rel" in fk:
                    row["k0"] = {"rms_mV": fk["rms_mV"], "w_rel": fk["w_rel"], "dV_mV": fk["dV_mV"], "k0_rel": fk["k0_rel"],
                                 "k0_1": fk["k0_1"]}
                    row["kinetic_supported"] = bool(row["status"] == "described" and fk["rms_mV"] <= KIN_GAIN * ft["rms_mV"]
                                                    and abs(math.log(fk["k0_rel"])) > KIN_MIN)
                rows.append(row)
            good = [x for x in rows if x["status"] in ("reference", "described")]
            last = good[-1] if len(good) >= 2 else None
            act = next((x for x in rows if x["status"] == "activation" and "w_rel" in x), None)
            out.append({"cell": r["cell"], "paper": r["paper"], "class": cls, "test_id": s["test_id"],
                        "rate_described": bool((described or {}).get(r["cell"], False)),
                        "i_sp_mA_g": 1e3 * s["i_sp_A_g"], "current_mA_cm2": s["current_mA_cm2"],
                        "series_status": s.get("status"), "reference_cycle": s.get("reference_cycle"),
                        "rate_fit_rms_mV": r["rate_fit"]["rms_mV"], "f_source": r["rate_fit"]["f_source"],
                        "n_cycles": len(cyc), "n_described": len(good), "rows": rows,
                        "statuses": {st: sum(x["status"] == st for x in rows) for st in sorted({x["status"] for x in rows})},
                        "usable": s.get("status") == "ok" and len(good) >= 2,
                        "last_cycle": last["cycle"] if last else None,
                        "w_rel_last": last["w_rel"] if last else None, "q_rel_last": last["q_rel"] if last else None,
                        "dV_last_mV": last["dV_mV"] if last else None, "dZ_last_ohm_cm2": last.get("dZ_ohm_cm2") if last else None,
                        "w_fade_per_100": slope_per_100([x["cycle"] for x in good], [x["w_rel"] for x in good]),
                        "dV_per_100_mV": slope_per_100([x["cycle"] for x in good], [x["dV_mV"] for x in good]),
                        "median_rms_mV": float(np.median([x["rms_mV"] for x in good])) if good else None,
                        "n_kinetic": sum(bool(x.get("kinetic_supported")) for x in good),
                        "k0_rel_last": (last.get("k0") or {}).get("k0_rel") if last else None,
                        "activation": {"w_rel": act["w_rel"], "q_rel": act["q_rel"], "dV_mV": act["dV_mV"],
                                       "rms_mV": act["rms_mV"]} if act else None})
    return out


def overview_figure(S, path):
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    for s in S:
        col = CLASS_COL.get(s["class"], GREY)
        if not s["usable"]:
            continue
        good = [x for x in s["rows"] if x["status"] in ("reference", "described")]
        cy = [x["cycle"] for x in good]
        ls, al = ("-", 0.85) if s["rate_described"] else ("--", 0.5)
        ax[0].plot(cy, [x["w_rel"] for x in good], ls, color=col, lw=1.3, alpha=al, marker="o", ms=3.5)
        ax[1].plot(cy, [x["dV_mV"] for x in good], ls, color=col, lw=1.3, alpha=al, marker="o", ms=3.5)
        for x in good[1:]:
            ax[2].plot(x["w_rel"], x["q_rel"], "o", ms=5.5, color=col, alpha=al, mew=0)
    for a in ax[:2]:
        a.set_xscale("log")
        a.set_xlabel("cycle")
    ax[0].axhline(1, color=INK2, lw=0.8)
    ax[0].set_ylabel("active sulfur left  w_S / w_S,ref")
    ax[0].set_title("a  loss of active sulfur", loc="left")
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].set_ylabel("polarization growth dV [mV]")
    ax[1].set_title("b  polarization growth at the cycling current", loc="left")
    pts = [v for s in S if s["usable"] for x in s["rows"] if x["status"] == "described" for v in (x["w_rel"], x["q_rel"])]
    lim = [min([0.3] + pts) - 0.02, max([1.05] + pts) + 0.03]
    ax[2].plot(lim, lim, color=INK2, lw=0.8)
    ax[2].set_xlim(lim); ax[2].set_ylim(lim)
    ax[2].set_xlabel("fitted active sulfur left  w_S / w_S,ref")
    ax[2].set_ylabel("measured capacity retention")
    ax[2].set_title("c  capacity loss vs active-sulfur loss", loc="left")
    h = [Line2D([], [], color=c, lw=2, label=k) for k, c in CLASS_COL.items() if any(s["class"] == k for s in S)]
    h += [Line2D([], [], color=GREY, lw=2, label="other")] if any(s["class"] not in CLASS_COL for s in S) else []
    if any(not s["rate_described"] for s in S if s["usable"]):
        h += [Line2D([], [], color=INK2, lw=1.2, ls="--", label="rate fit not 'described'")]
    for a in ax[:2]:
        a.set_xlabel("cycle (reference = first well-described cycle after the activation)")
    ax[0].legend(handles=h, fontsize=10, frameon=False, loc="lower left")
    ax[2].text(0.98, 0.04, "below the line: capacity lost\nto polarization (earlier cut-off)", transform=ax[2].transAxes,
               ha="right", va="bottom", fontsize=9, color=INK2)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def class_figure(S, path):
    """Trend per 100 cycles of every usable series with a span of >= MIN_SPAN cycles, by electrolyte class."""
    U = [s for s in S if s["usable"] and s["w_fade_per_100"] is not None]
    order = [c for c in list(CLASS_COL) if any(s["class"] == c for s in U)]
    others = sorted({s["class"] for s in U} - set(order))
    order += others
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    rng = np.random.default_rng(0)
    for k, (key, lab, scale) in enumerate((("w_fade_per_100", "active sulfur change per 100 cycles [%]", 100.0),
                                           ("dV_per_100_mV", "polarization growth per 100 cycles [mV]", 1.0))):
        a = ax[k]
        for j, cl in enumerate(order):
            ss = [s for s in U if s["class"] == cl]
            col = CLASS_COL.get(cl, GREY)
            for s in ss:
                x = j + rng.uniform(-0.18, 0.18)
                a.plot(x, scale * s[key], "o", ms=6.5, mew=1.2, color=col,
                       mfc=col if s["rate_described"] else "none", alpha=0.9)
            v = [scale * s[key] for s in ss]
            a.plot([j - 0.3, j + 0.3], [np.median(v)] * 2, color=INK, lw=2.2)
            a.text(j, 1.02, f"{len(ss)} ({len({s['paper'] for s in ss})})", transform=a.get_xaxis_transform(), ha="center",
                   fontsize=9, color=INK2)
        a.axhline(0, color=INK2, lw=0.8)
        a.set_xticks(range(len(order)))
        a.set_xticklabels([c.replace(" (", "\n(").replace("polymer / solid", "polymer /\nsolid") for c in order], fontsize=10)
        a.set_ylabel(lab)
        a.grid(axis="x", visible=False)
    ax[0].set_title("a  loss of active sulfur", loc="left", pad=18)
    ax[1].set_title("b  polarization growth", loc="left", pad=18)
    fig.legend(handles=[Line2D([], [], color=INK2, marker="o", ls="", label="series, rate fit 'described'"),
                        Line2D([], [], color=INK2, marker="o", ls="", mfc="none", label="series, rate fit not 'described'"),
                        Line2D([], [], color=INK, lw=2.2, label="median; numbers above: series (papers)")],
               fontsize=10, frameon=False, loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def examples_figure(S, run, mode, path, n=4):
    good = [s for s in S if s["usable"] and s["n_described"] >= 4]
    good.sort(key=lambda s: (s["w_rel_last"] or 1))
    pick = []
    for s in good:                                     # one per paper, largest fade first
        if s["paper"] not in {p["paper"] for p in pick}:
            pick.append(s)
        if len(pick) == n:
            break
    if not pick:
        return
    fig, ax = plt.subplots(1, len(pick), figsize=(4.6 * len(pick), 4.4), squeeze=False)
    for a, s in zip(ax[0], pick):
        r = json.loads((Path(run) / f"{s['cell']}.json").read_text())
        ser = next(x for x in r["series"] if x["test_id"] == s["test_id"] and abs(1e3 * x["i_sp_A_g"] - s["i_sp_mA_g"]) < 1e-6)
        cyc = ser["cycles"]
        cmap = plt.get_cmap("Blues")
        for k, c in enumerate(cyc):
            ft = c["fits"].get(mode, {})
            if c.get("status") not in ("reference", "described"):
                continue
            col = cmap(0.35 + 0.65 * k / max(len(cyc) - 1, 1))
            a.plot(c["q"], c["V"], "o", ms=2.5, color=col, mew=0)
            if "V_fit" in ft:
                a.plot(c["q"], ft["V_fit"], "-", color=INK, lw=1.0)
            a.text(c["q"][-1], c["V"][-1] - 0.04, f"{c['cycle']:g}", fontsize=8, color=INK2, ha="center", va="top")
        a.set_title(f"{s['cell'].rsplit('_C', 1)[0].replace('_', ' ')} C{s['cell'].rsplit('_C', 1)[1]}\n"
                    f"{s['class']}, {s['i_sp_mA_g']:.0f} mA/g", loc="left", fontsize=10)
        a.set_xlabel("capacity [mAh/g]")
    ax[0][0].set_ylabel("voltage [V]")
    fig.legend(handles=[Line2D([], [], color=BLUE, marker="o", ls="", ms=4, label="data, number = cycle (darker = later)"),
                        Line2D([], [], color=INK, lw=1.0, label="network v5 fit of each cycle (chemistry fixed; w_S and d per cycle)")],
               fontsize=10, frameon=False, loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def known_truth_figure(path_json, path):
    d = json.loads(Path(path_json).read_text())
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    var = [("fixed_geo", "fresh geometry kept", GREY), ("scaled_f", "f scaled with w_S (used)", BLUE),
           ("chem_err", "f scaled, chemistry off by ~1 sd", ORANGE)]
    for vn, lab, col in var:
        xa, ya, xv, yv = [], [], [], []
        for r in d["results"]:
            for s in r["states"]:
                ft = s.get("fits", {}).get(vn, {})
                if "w_rel" not in ft or s["k0_factor"] != 1.0:
                    continue
                xa.append(s["alpha"]); ya.append(ft["w_rel"])
                xv.append(s["dV_true_mV"]); yv.append(ft["dV_mV"])
        ax[0].plot(np.array(xa) + {"fixed_geo": -0.006, "scaled_f": 0, "chem_err": 0.006}[vn], ya, "o", ms=5, color=col,
                   alpha=0.8, mew=0, label=lab)
        ax[1].plot(xv, yv, "o", ms=5, color=col, alpha=0.8, mew=0, label=lab)
    ax[0].plot([0.55, 1.02], [0.55, 1.02], color=INK2, lw=0.8)
    ax[0].set_xlabel("true active fraction alpha"); ax[0].set_ylabel("fitted w_S / w_S,fresh")
    ax[0].set_title("a  active sulfur", loc="left"); ax[0].legend(fontsize=9, frameon=False)
    m = max(ax[1].get_xlim()[1], ax[1].get_ylim()[1])
    ax[1].plot([0, m], [0, m], color=INK2, lw=0.8)
    ax[1].set_xlabel("true polarization growth dZ x I [mV]"); ax[1].set_ylabel("fitted dV [mV]")
    ax[1].set_title("b  polarization growth", loc="left")
    # kinetic-loss state: two-parameter vs +k0
    labels, vals2, valsk, rms2, rmsk = [], [], [], [], []
    for r in d["results"]:
        for s in r["states"]:
            if s["k0_factor"] == 1.0 or "fits" not in s:
                continue
            f2, fk = s["fits"].get("scaled_f", {}), s["fits"].get("scaled_f+k0", {})
            if "dV_mV" in f2 and "dV_mV" in fk:
                vals2.append(f2["dV_mV"]); valsk.append(fk["dV_mV"]); rms2.append(f2["rms_mV"]); rmsk.append(fk["rms_mV"])
    x = np.arange(len(vals2))
    ax[2].bar(x - 0.2, rms2, 0.4, color=GREY, label="w_S + d: misfit [mV]")
    ax[2].bar(x + 0.2, rmsk, 0.4, color=BLUE, label="w_S + d + k0_1: misfit [mV]")
    ax[2].set_xticks([])
    ax[2].set_xlabel("cells x chemistries x currents with k0_1 x 0.5 (true dV = 0)")
    ax[2].set_title("c  a kinetic loss shows up as misfit", loc="left")
    ax[2].legend(fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=str(ROOT / "results" / "lispan" / "cycles" / "spandb_v5_cycles"))
    ap.add_argument("--mode", default="scaled")
    ap.add_argument("--analysis", default=str(ROOT / "report" / "spandb" / "analysis_v5_final.csv"))
    ap.add_argument("--known-truth", default=str(ROOT / "results" / "lispan" / "cycles" / "known_truth_cycles.json"))
    ap.add_argument("--tag", default="v5")
    a = ap.parse_args()
    an = list(csv.DictReader(open(a.analysis, encoding="utf-8")))
    classes = {r["cell"]: r["class"] for r in an}
    described = {r["cell"]: r["described"] == "True" for r in an}
    S = series_table(a.run, a.mode, classes, described)
    FIG.mkdir(parents=True, exist_ok=True)
    keys = ["cell", "paper", "class", "rate_described", "test_id", "i_sp_mA_g", "current_mA_cm2", "series_status", "usable", "reference_cycle",
            "last_cycle", "n_cycles", "n_described", "w_rel_last", "q_rel_last", "dV_last_mV", "dZ_last_ohm_cm2",
            "w_fade_per_100", "dV_per_100_mV", "median_rms_mV", "n_kinetic", "k0_rel_last", "rate_fit_rms_mV", "f_source"]
    with open(HERE / f"cycles_{a.tag}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(S)
    rows = [x for s in S for x in s["rows"]]
    U = [s for s in S if s["usable"]]
    good = [x for s in U for x in s["rows"] if x["status"] == "described"]
    summary = {"n_series": len(S), "n_cells": len({s["cell"] for s in S}), "n_papers": len({s["paper"] for s in S}),
               "n_curves": len(rows), "statuses": {st: sum(x["status"] == st for x in rows) for st in sorted({x["status"] for x in rows})},
               "usable_series": len(U), "usable_cells": len({s["cell"] for s in U}), "usable_papers": len({s["paper"] for s in U}),
               "described_after_reference": len(good),
               "median_rms_described_mV": float(np.median([x["rms_mV"] for x in good])) if good else None,
               "kinetic_supported": sum(bool(x.get("kinetic_supported")) for x in good),
               "below_identity": sum(x["q_rel"] < x["w_rel"] - 0.03 for x in good),
               "activation_median": {k: float(np.median([s["activation"][k] for s in U if s["activation"]]))
                                     for k in ("w_rel", "q_rel", "dV_mV")} if any(s["activation"] for s in U) else None,
               "by_class": {}}
    for key, sel in (("by_class", lambda s: True), ("by_class_rate_described", lambda s: s["rate_described"])):
        summary[key] = {}
        for cl in sorted({s["class"] for s in U}):
            ss = [s for s in U if s["class"] == cl and sel(s) and s["w_fade_per_100"] is not None]
            if not ss:
                continue
            summary[key][cl] = {"n_series": len(ss), "papers": len({s["paper"] for s in ss}),
                                "median_w_fade_per_100": float(np.median([s["w_fade_per_100"] for s in ss])),
                                "median_dV_per_100_mV": float(np.median([s["dV_per_100_mV"] for s in ss])),
                                "w_fade_q25_q75": [float(v) for v in np.percentile([s["w_fade_per_100"] for s in ss], [25, 75])],
                                "dV_q25_q75": [float(v) for v in np.percentile([s["dV_per_100_mV"] for s in ss], [25, 75])]}
    # carbonate vs every other class (Mann-Whitney), per series and per paper (median of the paper's series)
    from scipy.stats import mannwhitneyu
    T = [s for s in U if s["w_fade_per_100"] is not None]
    summary["carbonate_vs_other"] = {}
    for key in ("w_fade_per_100", "dV_per_100_mV"):
        a_ = [s[key] for s in T if s["class"] == "carbonate"]
        b_ = [s[key] for s in T if s["class"] != "carbonate"]
        pa, pb = {}, {}
        for s in T:
            (pa if s["class"] == "carbonate" else pb).setdefault(s["paper"], []).append(s[key])
        pa, pb = [float(np.median(v)) for v in pa.values()], [float(np.median(v)) for v in pb.values()]
        if len(a_) >= 3 and len(b_) >= 3:
            summary["carbonate_vs_other"][key] = {
                "series": [len(a_), len(b_)], "median": [float(np.median(a_)), float(np.median(b_))],
                "p_series": float(mannwhitneyu(a_, b_).pvalue), "papers": [len(pa), len(pb)],
                "median_papers": [float(np.median(pa)), float(np.median(pb))], "p_papers": float(mannwhitneyu(pa, pb).pvalue)}
    summary["usable_rate_described"] = sum(s["rate_described"] for s in U)
    summary["with_trend"] = sum(s["w_fade_per_100"] is not None for s in U)
    (HERE / f"cycles_{a.tag}.json").write_text(json.dumps({"summary": summary, "series": S}, indent=1, default=float))
    overview_figure(S, FIG / f"cyc_overview_{a.tag}.png")
    class_figure(S, FIG / f"cyc_classes_{a.tag}.png")
    examples_figure(S, a.run, a.mode, FIG / f"cyc_examples_{a.tag}.png")
    if Path(a.known_truth).exists():
        known_truth_figure(a.known_truth, FIG / "cyc_known_truth.png")
    print(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
