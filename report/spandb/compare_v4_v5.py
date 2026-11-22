"""SPAN-DB fits with network v4 (fixed Simanjuntak test cell) vs network v5 (each cell's geometry).

    python report/spandb/compare_v4_v5.py --spandb <span_db folder>
    python report/spandb/compare_v4_v5.py --spandb <span_db> --v4 spandb_v4ws_final --v5 spandb_v5_final --tag v4_v5

Both runs are turned into the analysis table of report/spandb/analyze_spandb.py (absolute step potentials U0_1..3,
real-cell resistance Z_cell, utilization per S, described flag), so the parameters are compared in the same units.
Outputs: report/spandb/compare_<tag>.json (counts, per-class described, per-cell table, parameter shifts) and
report/spandb/figures/sdb_<tag>.png:
  a  misfit per cell, v4 vs v5 (marker = described by v4 / v5)
  b  shift v5 - v4 of U0_1, U0_2, U0_3 for cells described by both, against the cell's sulfur loading
  c  real-cell resistance v5 vs v4 for cells described by both (loading reported)
"""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from analyze_spandb import CLASS_ORDER, build_table  # noqa: E402
from make_spandb_figures import load  # noqa: E402

PARAMS = [("U0_1_mV", "sd_U0_1", "U0,1 [mV]"), ("U0_2_mV", "sd_U0_2", "U0,2 [mV]"), ("U0_3_mV", "sd_U0_3", "U0,3 [mV]"),
          ("ln_k0_1", None, "ln k0,1"), ("b_12", None, "b1,2"), ("util_S", None, "w_S per S"),
          ("Z_cell_ohm_cm2", None, "Z_cell [Ohm cm2]")]


def med(v):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return float(np.median(v)) if v else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spandb", required=True)
    ap.add_argument("--v4", default="spandb_v4ws_final")
    ap.add_argument("--v5", default="spandb_v5_final")
    ap.add_argument("--tag", default="v4_v5")
    a = ap.parse_args()
    r4, r5 = load(a.v4), load(a.v5)
    t4 = {r["cell"]: r for r in build_table(a.spandb, r4)}
    t5 = {r["cell"]: r for r in build_table(a.spandb, r5)}
    raw5 = {r["cell"]: r for r in r5 if r.get("status") == "fitted"}
    both = sorted(set(t4) & set(t5))
    out = {"v4": a.v4, "v5": a.v5, "n_fitted": {"v4": len(t4), "v5": len(t5), "both": len(both)},
           "only_v4": sorted(set(t4) - set(t5)), "only_v5": sorted(set(t5) - set(t4))}
    for k, t in (("v4", t4), ("v5", t5)):
        out[f"good_{k}"] = sum(r["good"] for r in t.values())
        out[f"described_{k}"] = sum(r["described"] for r in t.values())
        out[f"median_misfit_{k}"] = med([r["rms_mV"] for r in t.values()])
        out[f"described_papers_{k}"] = len({r["paper"] for r in t.values() if r["described"]})
    trans = {"both": 0, "v4_only": 0, "v5_only": 0, "neither": 0}
    for c in both:
        d4, d5 = t4[c]["described"], t5[c]["described"]
        trans["both" if d4 and d5 else "v4_only" if d4 else "v5_only" if d5 else "neither"] += 1
    out["described_transitions"] = trans
    out["by_class"] = {}
    for cl in CLASS_ORDER:
        out["by_class"][cl] = {k: [sum(r["described"] for r in t.values() if r["class"] == cl),
                                   sum(1 for r in t.values() if r["class"] == cl)] for k, t in (("v4", t4), ("v5", t5))}
    # misfit change
    dm = [t5[c]["rms_mV"] - t4[c]["rms_mV"] for c in both]
    out["misfit_change_mV"] = {"median": med(dm), "improved_gt_2": sum(x < -2 for x in dm), "worse_gt_2": sum(x > 2 for x in dm)}
    # v4 cells with Z at its lower bound
    z0 = [c for c in both if t4[c]["Z_fit_ohm_cm2"] < 0.5]
    out["v4_Z_zero"] = {"n": len(z0), "median_misfit_v4": med([t4[c]["rms_mV"] for c in z0]),
                        "median_misfit_v5": med([t5[c]["rms_mV"] for c in z0]),
                        "described_v4": sum(t4[c]["described"] for c in z0), "described_v5": sum(t5[c]["described"] for c in z0)}
    # parameter shifts for cells described by both
    db = [c for c in both if t4[c]["described"] and t5[c]["described"]]
    shifts = {}
    for key, sdkey, _ in PARAMS:
        v = [(t5[c][key] - t4[c][key]) for c in db if t4[c].get(key) is not None and t5[c].get(key) is not None]
        if v:
            shifts[key] = {"n": len(v), "median": float(np.median(v)), "q25": float(np.percentile(v, 25)),
                           "q75": float(np.percentile(v, 75))}
    out["shifts_described_both"] = shifts
    # geometry provenance of the v5 fits
    src = {}
    for c, r in raw5.items():
        g = r.get("geometry") or {}
        key = g.get("f_source", "?") + ("+loading_prior" if "loading_prior" in g.get("notes", []) else "")
        src[key] = src.get(key, 0) + 1
    out["v5_geometry_sources"] = src
    out["v5_geometry_clipped"] = sum("geometry_clipped" in (r.get("geometry") or {}).get("notes", []) for r in raw5.values())
    out["v5_transport_flags"] = {
        "transport_load": sum(any(f["flag"] == "transport_load" for f in r["fit"]["flags"]) for r in raw5.values()),
        "outside_domain": sum(any(f["flag"] == "outside_domain" for f in r["fit"]["flags"]) for r in raw5.values())}
    out["cells"] = [{"cell": c, "class": t5[c]["class"], "loading": t5[c]["loading_S_mg_cm2"],
                     "rms_v4": t4[c]["rms_mV"], "rms_v5": t5[c]["rms_mV"], "described_v4": t4[c]["described"],
                     "described_v5": t5[c]["described"],
                     **{f"{k}_v4": t4[c].get(k) for k, _, _ in PARAMS}, **{f"{k}_v5": t5[c].get(k) for k, _, _ in PARAMS},
                     "L_cat_um": (raw5[c].get("geometry") or {}).get("L_cat_um"), "f": (raw5[c].get("geometry") or {}).get("f"),
                     "f_source": (raw5[c].get("geometry") or {}).get("f_source")} for c in both]
    (HERE / f"compare_{a.tag}.json").write_text(json.dumps(out, indent=1, default=float))
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    x = np.array([t4[c]["rms_mV"] for c in both]); y = np.array([t5[c]["rms_mV"] for c in both])
    col = ["#500000" if t5[c]["described"] else "#9A988F" for c in both]
    mk = ["o" if t4[c]["described"] else "x" for c in both]
    for xi, yi, ci, mi in zip(x, y, col, mk):
        ax[0].scatter(xi, yi, color=ci, marker=mi, s=22)
    lim = [1, max(x.max(), y.max()) * 1.2]
    ax[0].plot(lim, lim, color="0.5", lw=0.8); ax[0].axhline(25, color="0.7", ls="--"); ax[0].axvline(25, color="0.7", ls="--")
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlim(lim); ax[0].set_ylim(lim)
    ax[0].set_xlabel("misfit with v4 [mV]"); ax[0].set_ylabel("misfit with v5 [mV]")
    ax[0].set_title("a  misfit (o described by v4, x not; maroon = described by v5)", loc="left", fontsize=10)
    for k, (key, _, lab) in enumerate(PARAMS[:3]):
        pts = [(t5[c]["loading_S_mg_cm2"], t5[c][key] - t4[c][key]) for c in db if t5[c]["loading_S_mg_cm2"]]
        if pts:
            px, py = zip(*pts)
            ax[1].scatter(np.array(px) * (1 + 0.03 * (k - 1)), py, s=16, label=lab, color=["#2f5d8a", "#500000", "#c9864c"][k])
    ax[1].axhline(0, color="0.5", lw=0.8); ax[1].set_xscale("log")
    ax[1].set_xlabel("sulfur loading [mg S/cm²]"); ax[1].set_ylabel("v5 − v4 [mV]")
    ax[1].set_title("b  step potentials, cells described by both", loc="left", fontsize=10); ax[1].legend(fontsize=8, frameon=False)
    pz = [(t4[c]["Z_cell_ohm_cm2"], t5[c]["Z_cell_ohm_cm2"]) for c in db
          if t4[c]["Z_cell_ohm_cm2"] is not None and t5[c]["Z_cell_ohm_cm2"] is not None]
    if pz:
        zx, zy = zip(*pz)
        ax[2].scatter(zx, zy, s=18, color="#500000")
        m = max(max(zx), max(zy)) * 1.1
        ax[2].plot([0, m], [0, m], color="0.5", lw=0.8)
    ax[2].set_xlabel("Z_cell with v4 [Ω cm²]"); ax[2].set_ylabel("Z_cell with v5 [Ω cm²]")
    ax[2].set_title("c  real-cell resistance, described by both", loc="left", fontsize=10)
    for a_ in ax:
        a_.grid(alpha=0.25)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / f"sdb_{a.tag}.png", dpi=150)
    print(json.dumps({k: v for k, v in out.items() if k not in ("cells",)}, indent=1, default=float))
    print("written", HERE / f"compare_{a.tag}.json", HERE / "figures" / f"sdb_{a.tag}.png")


if __name__ == "__main__":
    main()
