"""Per-cycle fits of SPAN-DB cycling curves with network v5 (docs/SPANDB_CYCLES.md).

A cell's chemistry (dU0_2, dU0_3rel2, b_12, b_3, k0_1), series resistance Z_CC and model geometry come from its
two-curve rate fit (scripts/lispan_spandb_fit.py, network v5).  Every discharge curve of a cycling series (same test,
same specific current, three or more cycle numbers) is then fitted on its own with only what ageing should change:
  w_S    active-sulfur factor (capacity per gram of the original sulfur / model capacity): loss of active sulfur
  d      common voltage shift [V]: with one current per cycle a shift d and an ohmic drop Z I cannot be told apart, so
         the growth of the polarization is dV = -(d - d_ref) [mV] at the cycling current; with a reported loading it is
         also given as a resistance growth dZ = dV / I_real [Ohm cm2] (I_real = i_sp x loading in the data basis).
         d may move both ways (the cycling cell need not match the rate-test cell), Z_CC >= 0 could not.
Variant '+k0': k0_1 free as well (a kinetic loss competes with the voltage shift).

Model cell per cycle (docs/SPANDB_CYCLES.md "Known-truth test" decides between them):
  fixed   the rate fit's geometry (L, f).  The model C-rate per active sulfur is right, the model current density is
          w_geo / w_S x the real one (w_geo: the w_S at which the rate-fit geometry carries the real current density,
          geometry.w_S_geometry), so the model's own transport drop is overstated by that factor
  scaled  L kept, f = f_ref w_S / w_geo (one or two correction iterations): current density right, porosity too high
          (the inactive SPAN is taken out of the volume)

Series: discharge, specific capacity, qc not rejected, known specific current and cycle number, test_type 'cycling',
the capacity basis of the rate fit; partial curves (points starting beyond 15 % of the end capacity) dropped.  Every
curve is fitted; reference_and_changes() then gives each cycle a status (activation = cycle 1, transition, outlier,
rate_edge, misfit, reference, described) and the changes relative to the reference cycle, the first well-described
cycle >= 2 (SPAN's discharge voltage keeps rising over the first cycles after the activation, a shape the model does
not describe).

    python scripts/lispan_spandb_cycles.py --spandb <span_db> --rate-fits results/lispan/spandb_v5_final \
        --analysis report/spandb/analysis_v5_final.csv --described-only --mode scaled --workers 2
    python scripts/lispan_spandb_cycles.py --spandb <span_db> --mode scaled --rereference      # statuses only, no refit
Output: results/lispan/cycles/<run>/<cell>.json, summary.csv, summary.json.
"""

import argparse
import csv
import json
import math
from multiprocessing import Pool
from pathlib import Path
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import numpy as np  # noqa: E402
import torch  # noqa: E402

from dfn_pinn.lispan.two_curve import Curve, TwoCurveFit, network_sd_for  # noqa: E402

V5 = ROOT / "results" / "lispan_geo_runs" / "geo_v5_warm_s0" / "best.pt"
OUT = ROOT / "results" / "lispan" / "cycles"
CHEM = ("dU0_2", "dU0_3rel2", "b_12", "b_3", "k0_1", "Z_CC")
F_BOX, L_BOX = (1.0, 5.0), (20.0, 200.0)
MIN_CYCLES = 3
PARTIAL_START = 0.15
D_BOUND_CYCLES = 0.5      # V: |d| bound of the per-cycle fits (d is an exact shift; a large resistance growth at a high
                          # current, e.g. +60 Ohm cm2 at 4 mA/cm2 = 250 mV, needs more than the rate fits' 0.2 V)
_W = {}


# ---------------------------------------------------------------------- one curve
def cycle_geometry(geo_ref, w, mode):
    """Model cell for active-sulfur factor w: (geo dict, w at which it carries the real current density, notes)."""
    L, f, wg = geo_ref["L_cat_um"], geo_ref["f"], geo_ref["w_geo"]
    if mode == "fixed":
        return {"L_cat_um": L, "f": f}, wg, []
    f_new, notes = f * w / wg, []
    if not F_BOX[0] <= f_new <= F_BOX[1]:                 # keep the sulfur per area: L follows the clipped f
        fc = min(max(f_new, F_BOX[0]), F_BOX[1])
        L, f_new = L * f_new / fc, fc
        notes.append("geometry_clipped")
    if not L_BOX[0] <= L <= L_BOX[1]:
        L = min(max(L, L_BOX[0]), L_BOX[1])
        notes.append("geometry_clipped")
    return {"L_cat_um": L, "f": f_new}, w, notes


def cycle_fit(model, curve, fixed, geo_ref, mode="fixed", starts=4, net_sd=None, max_iter=3):
    """Fit one curve with the parameters in `fixed` held (natural units, as TwoCurveFit); free: the rest (w_S, d, and
    k0_1 if it is not in fixed).  geo_ref: {L_cat_um, f, w_geo}.  Returns a dict (w_S, d_mV, k0_1, rms_mV, ...)."""
    w_try = float(np.max(curve.q)) / 1080.0                 # first guess (TwoCurveFit.data_start rule)
    geo, w_geo, notes = cycle_geometry(geo_ref, w_try if mode == "scaled" else geo_ref["w_geo"], mode)
    fit = TwoCurveFit(model, [curve], fixed=fixed, network_sd=net_sd, geo=geo, d_bound=D_BOUND_CYCLES)
    sols = fit.fit(starts, 0)
    iters = 1
    if mode == "scaled":
        for _ in range(max_iter - 1):
            w1 = math.exp(fit.full(sols[0].x)[0])
            if abs(math.log(w1 / w_geo)) <= 0.02:
                break
            geo, w_geo, notes = cycle_geometry(geo_ref, w1, mode)
            fit2 = TwoCurveFit(model, [curve], fixed=fixed, network_sd=net_sd, geo=geo, d_bound=D_BOUND_CYCLES)
            x0s = [s.x for s in sols[:2]] + [fit2.data_start()]
            sols = sorted((fit2.fit_from(x0) for x0 in x0s), key=lambda s: s.cost)
            fit, iters = fit2, iters + 1
    rep = fit.report(sols)
    p = rep["params"]
    return {"w_S": p["w_S"], "d_mV": 1e3 * p["d"], "k0_1": p["k0_1"], "sd": rep["sd"], "rms_mV": rep["rms_mV"],
            "T_max": rep["T_max"][0], "model_rate": rep["model_rates"][0],
            "transport_load_A_m": (rep.get("transport_load_A_m") or [None])[0], "geo": geo, "w_geo": w_geo,
            "iterations": iters, "geo_notes": notes,
            "flags": sorted({fl["flag"] for fl in rep["flags"] if fl["level"] != "info"}),
            "V_fit": fit.model_curves(np.asarray(rep["x"]))[0].tolist()}


# ---------------------------------------------------------------------- SPAN-DB series
def cycle_series(db, cell_id, x_basis):
    """Cycling series of a cell: {(test_id, i_sp): [rows sorted by cycle]} with >= MIN_CYCLES distinct cycles."""
    from lispan_spandb_fit import curve_rows
    rows, _, _ = curve_rows(db, cell_id)
    grp, dropped = {}, []
    for r in rows:
        if r["test_type"] != "cycling" or r["cycle"] is None or r["x_basis"] != x_basis:
            continue
        q = r["q_raw"]
        if float(np.min(q)) > PARTIAL_START * float(np.max(q)):
            dropped.append(r["curve_id"])
            continue
        grp.setdefault((r["test_id"], round(r["i_sp"], 9)), {}).setdefault(r["cycle"], r)
    out = {k: [v[c] for c in sorted(v)] for k, v in grp.items() if len(v) >= MIN_CYCLES}
    return out, dropped


MISFIT_OK = 25.0          # mV: a cycle is described when its misfit is at most this (the rate fits' threshold)
OUTLIER_Q = 0.67          # a curve ending below this fraction of a LATER cycle's end capacity is an outlier
                          # (capacity does not come back ~1.5x; a truncated or mislabelled digitized curve)


def reference_and_changes(ser, variants, main):
    """Status of every cycle of a series and the changes relative to the reference cycle (in place).

    Status: activation (cycle 1), outlier (end capacity < OUTLIER_Q x a later cycle's), rate_edge (w_S at the bound where
    the curve sits at the network's rate limit), misfit (> MISFIT_OK), transition (a non-activation cycle before the
    reference: SPAN's discharge voltage keeps rising over the first cycles after the activation), reference, described.
    Reference: the lowest cycle >= 2 that is neither an outlier nor at the rate edge and whose main-variant misfit is
    <= MISFIT_OK.  Changes for every variant: w_rel = w_S / w_S,ref, dV = -(d - d_ref) [mV], dZ = dV / I [Ohm cm2],
    k0_rel (k0 variants)."""
    cyc = ser["cycles"]
    for k, c in enumerate(cyc):
        ft = c["fits"].get(main, {})
        later = [x["q_end"] for x in cyc[k + 1:]]
        if c["activation"]:
            st = "activation"
        elif "w_S" not in ft:
            st = "error"
        elif later and c["q_end"] < OUTLIER_Q * max(later):
            st = "outlier"
        elif "rate_edge" in ft.get("flags", []):
            st = "rate_edge"
        elif ft["rms_mV"] > MISFIT_OK:
            st = "misfit"
        else:
            st = "described"
        c["status"] = st
    ref = next((k for k, c in enumerate(cyc) if c["status"] == "described"), None)
    ser["reference_cycle"] = cyc[ref]["cycle"] if ref is not None else None
    if ref is None:
        ser["status"] = "no_reference"
        return ser
    ser["status"] = "ok"
    for k, c in enumerate(cyc[:ref]):
        if c["status"] in ("described", "misfit"):         # outliers and rate-edge cycles keep their status
            c["status"] = "transition"
    cyc[ref]["status"] = "reference"
    I = ser.get("current_mA_cm2")
    for vn in variants:
        rf = cyc[ref]["fits"].get(vn, {})
        for c in cyc:
            ft = c["fits"].get(vn, {})
            for key in ("w_rel", "dV_mV", "dZ_ohm_cm2", "k0_rel"):
                ft.pop(key, None)
            if "w_S" in ft and "w_S" in rf:
                ft["w_rel"] = ft["w_S"] / rf["w_S"]
                ft["dV_mV"] = -(ft["d_mV"] - rf["d_mV"])                     # polarization growth
                ft["dZ_ohm_cm2"] = ft["dV_mV"] / I if I else None           # mV / (mA/cm2) = Ohm cm2
                ft["k0_rel"] = ft["k0_1"] / rf["k0_1"]
    return ser


def to_curve(r, frac, n):
    from lispan_spandb_fit import to_curve as tc
    return tc(r, frac, n)


def _init(network):
    torch.set_num_threads(1)
    from lispan_spandb_fit import load_network
    _W["model"] = load_network(network)
    _W["net_sd"] = network_sd_for(network)


def run_cell(job):
    cell_id, rate_fit, args = job
    from lispan_spandb_fit import load_db
    db = _W.setdefault("db", load_db(args["spandb"]))
    model = _W["model"]
    t0 = time.time()
    try:
        x_basis = rate_fit["x_bases"][0]
        p = rate_fit["fit"]["params"]
        g = rate_fit["geometry"]
        geo_ref = {"L_cat_um": g["L_cat_um"], "f": g["f"], "w_geo": g["w_S_geometry"]}
        fixed = {n: p[n] for n in CHEM}
        el = db["electrodes"].get(db["cells"][cell_id]["electrode_id"], {})
        rep_geo = (g.get("reported") or {})
        load_basis = rep_geo.get("loading_basis_mg_cm2")
        series, dropped = cycle_series(db, cell_id, x_basis)
        base = {"cell": cell_id, "paper": rate_fit["paper"], "electrolyte_family": rate_fit["electrolyte_family"],
                "electrolyte": rate_fit["electrolyte"], "x_basis": x_basis, "rate_fit": {
                    "params": p, "rms_mV": rate_fit["fit"]["rms_mV"], "geometry": geo_ref, "f_source": g["f_source"],
                    "geo_notes": g["notes"], "calibration": rate_fit["calibration"]},
                "loading_basis_mg_cm2": load_basis, "partial_dropped": dropped}
        if not series:
            return {**base, "status": "skipped", "reason": "no cycling series with >= 3 cycles on the rate fit's basis"}
        out_series = []
        for (tid, i_sp), rows in sorted(series.items()):
            cyc_rows = []
            for r in rows:
                c = to_curve(r, args["frac"], args["n_points"])
                row = {"cycle": r["cycle"], "curve_id": r["curve_id"], "label": r["label"], "figure": r["figure"],
                       "qc": r["qc"], "q_end": float(np.max(r["q_raw"])), "q": c.q.tolist(), "V": c.V.tolist(),
                       "activation": r["cycle"] == 1, "fits": {}}
                for vn, (mode, free_k) in args["variants"].items():
                    fx = dict(fixed)
                    if free_k:
                        fx.pop("k0_1")
                    try:
                        row["fits"][vn] = cycle_fit(model, c, fx, geo_ref, mode, args["starts"], _W["net_sd"])
                    except ValueError as exc:
                        row["fits"][vn] = {"error": str(exc)}
                cyc_rows.append(row)
            ser = {"test_id": tid, "i_sp_A_g": i_sp, "current_mA_cm2": i_sp * load_basis if load_basis else None,
                   "cycles": cyc_rows}                                   # A/g x mg/cm2 = mA/cm2
            reference_and_changes(ser, list(args["variants"]), args["main"])
            out_series.append(ser)
        return {**base, "status": "fitted", "series": out_series, "wall_s": time.time() - t0}
    except Exception as exc:                                            # noqa: BLE001 - record and go on
        return {"cell": cell_id, "status": "error", "reason": repr(exc), "trace": traceback.format_exc()[-1500:]}


def write_summary(out, results, main_variant):
    rows = []
    for r in sorted(results, key=lambda r: r["cell"]):
        if r["status"] != "fitted":
            rows.append({"cell": r["cell"], "status": r["status"], "reason": r.get("reason")})
            continue
        for s in r["series"]:
            for c in s["cycles"]:
                ft = c["fits"].get(main_variant, {})
                fk = c["fits"].get(main_variant + "+k0", {})
                rows.append({"cell": r["cell"], "paper": r["paper"], "class_raw": r["electrolyte_family"], "status": "fitted",
                             "test_id": s["test_id"], "i_sp_A_g": s["i_sp_A_g"], "current_mA_cm2": s["current_mA_cm2"],
                             "reference_cycle": s.get("reference_cycle"), "cycle": c["cycle"], "status": c.get("status"),
                             "q_end": c["q_end"],
                             "rms_mV": ft.get("rms_mV"), "w_S": ft.get("w_S"), "w_rel": ft.get("w_rel"),
                             "d_mV": ft.get("d_mV"), "dV_mV": ft.get("dV_mV"),
                             "dZ_ohm_cm2": ft.get("dZ_ohm_cm2"), "T_max": ft.get("T_max"), "flags": ";".join(ft.get("flags", [])),
                             "error": ft.get("error"),
                             "k0_rms_mV": fk.get("rms_mV"), "k0_w_rel": fk.get("w_rel"), "k0_rel": fk.get("k0_rel"),
                             "k0_dV_mV": fk.get("dV_mV")})
    keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[-1]).index(k) if k in rows[-1] else 99)
    with open(out / "summary.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spandb", required=True)
    ap.add_argument("--network", default=str(V5))
    ap.add_argument("--rate-fits", default=str(ROOT / "results" / "lispan" / "spandb_v5_final"))
    ap.add_argument("--analysis", default=str(ROOT / "report" / "spandb" / "analysis_v5_final.csv"),
                    help="analysis table of the rate fits (column 'described')")
    ap.add_argument("--described-only", action="store_true")
    ap.add_argument("--cells", nargs="*", default=None)
    ap.add_argument("--mode", choices=["fixed", "scaled"], default="fixed", help="model cell per cycle (main variant)")
    ap.add_argument("--frac", type=float, default=0.90)
    ap.add_argument("--n-points", type=int, default=80)
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", default=str(OUT / "spandb_v5_cycles"))
    ap.add_argument("--rereference", action="store_true",
                    help="re-apply reference_and_changes to the per-cell JSONs in --out (no refit) and rebuild the summary")
    a = ap.parse_args()
    variants = {a.mode: (a.mode, False), a.mode + "+k0": (a.mode, True)}
    if a.rereference:
        out = Path(a.out)
        res = [json.loads(f.read_text()) for f in sorted(out.glob("*.json")) if not f.name.startswith("summary")]
        for r in res:
            for ser in r.get("series", []):
                reference_and_changes(ser, list(variants), a.mode)
            (out / f"{r['cell']}.json").write_text(json.dumps(r, indent=1, default=float))
        write_summary(out, res, a.mode)
        print("re-referenced", len(res), "cells in", out)
        return
    from lispan_spandb_fit import load_db
    db = load_db(a.spandb)
    rf_dir = Path(a.rate_fits)
    fits = {}
    for f in sorted(rf_dir.glob("*.json")):
        if f.name.startswith("summary"):
            continue
        r = json.loads(f.read_text())
        if r.get("status") == "fitted" and r.get("geometry"):
            fits[r["cell"]] = r
    cells = sorted(fits)
    if a.described_only:
        an = {r["cell"]: r for r in csv.DictReader(open(a.analysis, encoding="utf-8"))}
        cells = [c for c in cells if an.get(c, {}).get("described") == "True"]
    if a.cells:
        cells = [c for c in cells if c in a.cells]
    # cells that have a cycling series at all (cheap pre-filter)
    from lispan_spandb_fit import curve_rows  # noqa: F401
    keep = []
    for c in cells:
        s, _ = cycle_series(db, c, fits[c]["x_bases"][0])
        if s:
            keep.append(c)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    print(f"{len(keep)} of {len(cells)} cells have a cycling series; variants {list(variants)}", flush=True)
    args = {"spandb": a.spandb, "frac": a.frac, "n_points": a.n_points, "starts": a.starts, "variants": variants,
            "main": a.mode}
    results, t0 = [], time.time()
    with Pool(a.workers, initializer=_init, initargs=(a.network,)) as pool:
        for r in pool.imap_unordered(run_cell, [(c, fits[c], args) for c in keep]):
            results.append(r)
            (out / f"{r['cell']}.json").write_text(json.dumps(r, indent=1, default=float))
            if r["status"] != "fitted":
                print(f"{r['cell']:30s} {r['status']}: {r.get('reason')}", flush=True)
                continue
            for s in r["series"]:
                parts = []
                for c in s["cycles"]:
                    ft = c["fits"].get(a.mode, {})
                    if "w_rel" in ft:
                        parts.append(f"{c['cycle']:g}:{ft['w_rel']:.2f}/{ft['dV_mV']:+.0f}/{ft['rms_mV']:.0f}")
                    else:
                        parts.append(f"{c['cycle']:g}:" + ("err" if "error" in ft else "-"))
                print(f"{r['cell']:30s} {r['electrolyte_family'][:10]:10s} {1e3 * s['i_sp_A_g']:6.0f} mA/g | "
                      + " ".join(parts) + f" ({r['wall_s']:.0f} s)", flush=True)
    write_summary(out, results, a.mode)
    (out / "summary.json").write_text(json.dumps({"network": a.network, "rate_fits": a.rate_fits, "mode": a.mode,
                                                  "n_cells": len(keep), "wall_s": time.time() - t0,
                                                  "cells": sorted(r["cell"] for r in results)}, indent=1))
    print("written", out, f"({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
