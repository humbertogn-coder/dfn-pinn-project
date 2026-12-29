#!/usr/bin/env python
"""JES revision, analysis 10: control of the simulated recovery test with a fixed cathode and the SAME surrogate.

    python paper/jes_revision/analysis/a10_fixed_cathode_control.py [--workers 2]

In the recovery test (scripts/lispan_geo_known_truth.py; Figure 3b-d, Table S10) the case "fixed geometry" uses the
fixed-geometry surrogate, whose cell has a 618 um glass-fibre separator, while the 20 simulated cells have the 25 um
polyolefin separator of the geometry-dependent surrogate.  That case therefore changes the separator and the cathode at
once.  Here the same 20 cells (5 cathodes x 4 sets of reaction parameters, 0.2 and 2 C, no noise) are fitted with the
geometry-dependent surrogate and a cathode fixed at 100 um, f = 1 (the cathode of the fixed-geometry surrogate), so that
only the cathode is wrong.  The fit with the true geometry is repeated as a check of the stored test.

Needs the weights of the geometry-dependent surrogate (level 2).  About 25 min on two cores.
Writes paper/jes_revision/results/a10_fixed_cathode_control.json.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))
import lispan_geo_known_truth as K  # noqa: E402

OUT = ROOT / "paper" / "jes_revision" / "results"
FIXED = {"L_cat_um": 100.0, "f": 1.0}
CFG = {"rates": [0.2, 2.0], "Z": 0.002, "frac": 0.90, "n_points": 80, "starts": 8}
CASES = ["p0", "litHao", "litChen", "litSpan300"]
PREDICT = [0.5, 1.0]


def run(job):
    gname, cid, chem = job
    v5 = K._W["v5"]
    spec = v5.chem_inputs
    L, f = K.GEOMS[gname]
    geo = {"L_cat_um": L, "f": f}
    x_true = np.array([0.0] + K.chem_vector(spec, chem) + [0.0, CFG["Z"]])
    p_geo = K.fv_params(v5.p, spec, x_true, geo)
    cal = []
    for r in CFG["rates"]:
        i_sp = r * K.ONE_C / K.m_S_g(v5.p)
        prot = K.LiSPANProtocol(current=i_sp * K.m_S_g(v5.p) * K.mass_ratio(L, f), ramp_s=30.0)
        res = None
        for tol in (1e-6, 1e-5):
            try:
                _, res = K.solve(p_geo, prot, N_c=20, N_s=10, n_out=1200, rtol=tol)
                break
            except (RuntimeError, ValueError, FloatingPointError, np.linalg.LinAlgError):
                res = None
        if res is None:
            return {"geometry": gname, "case": cid, "error": f"solver failed at {r:g} C"}
        Q, V = np.asarray(res["Q_mAh_gS"]), np.asarray(res["V"])
        q = np.linspace(max(15.0, i_sp * 100.0 / 3.6), CFG["frac"] * Q[-1], CFG["n_points"])
        cal.append(K.Curve(i_sp, q, np.interp(q, Q, V), f"{r:g} C"))
    pred = []
    for r in PREDICT:                                   # currents between the two fitted ones, as in the stored test
        i_sp = r * K.ONE_C / K.m_S_g(v5.p)
        prot = K.LiSPANProtocol(current=i_sp * K.m_S_g(v5.p) * K.mass_ratio(L, f), ramp_s=30.0)
        try:
            _, res = K.solve(p_geo, prot, N_c=20, N_s=10, n_out=1200, rtol=1e-6)
        except (RuntimeError, ValueError, FloatingPointError, np.linalg.LinAlgError):
            continue
        Q, V = np.asarray(res["Q_mAh_gS"]), np.asarray(res["V"])
        q = np.linspace(max(15.0, i_sp * 100.0 / 3.6), CFG["frac"] * Q[-1], CFG["n_points"])
        pred.append(K.Curve(i_sp, q, np.interp(q, Q, V), f"{r:g} C"))
    out = {"geometry": gname, "case": cid, "L_cat_um": L, "f": f}
    for name, g in (("fixed_cathode", FIXED), ("true_geometry", geo)):
        ft = K.fit_one(K._W["v5"], cal, x_true, CFG, g, K._W["sd5"], pred)
        e = ft["err"]
        u1 = e["d"]
        # with the true geometry the error of Z is direct; with the fixed cathode the resistance of the fit refers to the
        # area of that cathode and is converted to the area of the simulated cell with the fitted scale factor, as for
        # the fixed-geometry surrogate in make_figures.py (known_truth)
        z = e["Z_CC"]
        if name == "fixed_cathode":
            z = 1e4 * (ft["params"]["Z_CC"] * K.mass_ratio(g["L_cat_um"], g["f"]) / (ft["params"]["w_S"] * K.mass_ratio(L, f)) - CFG["Z"])
        out[name] = {"error_U1_mV": u1, "error_U2_mV": u1 + e["dU0_2"], "error_U3_mV": u1 + e["dU0_2"] + e["dU0_3rel2"],
                     "error_k1_pct": e["k0_1"], "error_b12_pct": e["b_12"], "error_b3_pct": e["b_3"], "error_u_pct": e["w_S"],
                     "error_Z_ohm_cm2": z,
                     "predictions_mV": {k: v["rms_mV"] for k, v in ft["predictions"].items() if "rms_mV" in v},
                     "misfit_mV": ft["rms_mV"], "flags": ft["flags"]}
    return out


def rms(rows, name, sel=lambda r: True):
    keep = [r[name] for r in rows if name in r and sel(r)]
    return {"cells": len(keep), "largest_misfit_mV": float(max(k["misfit_mV"] for k in keep)),
            "smallest_misfit_mV": float(min(k["misfit_mV"] for k in keep)),
            "largest_interpolated_prediction_mV": float(max((v for k in keep for v in k["predictions_mV"].values()), default=np.nan)),
            **{k: float(np.sqrt(np.mean([x[f"error_{k}_mV"] ** 2 for x in keep]))) for k in ("U1", "U2", "U3")},
            **{f"{k}_pct": float(np.sqrt(np.mean([x[f"error_{k}_pct"] ** 2 for x in keep]))) for k in ("k1", "b12", "b3", "u")},
            "Z_ohm_cm2": float(np.sqrt(np.mean([x["error_Z_ohm_cm2"] ** 2 for x in keep])))}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    design = json.loads((ROOT / "configs" / "lispan_chem_design_v3.json").read_text(encoding="utf-8"))
    chems = {}
    for c in design["eval_cases"]:
        chems.setdefault(c["id"].split("_")[0], c["chem"])
    jobs = [(g, cid, chems[cid]) for g in K.GEOMS for cid in CASES]
    t0 = time.time()
    rows = []
    with Pool(a.workers, initializer=K._init, initargs=(str(K.V5), str(K.V4))) as pool:
        for r in pool.imap_unordered(run, jobs):
            rows.append(r)
            print(r["geometry"], r["case"], r.get("error", ""), round(time.time() - t0), flush=True)
    rows.sort(key=lambda r: (list(K.GEOMS).index(r["geometry"]), CASES.index(r["case"])))
    res = {"fixed_cathode": FIXED, "settings": CFG, "cathodes": {k: list(v) for k, v in K.GEOMS.items()},
           "rms_fixed_cathode": rms(rows, "fixed_cathode"),
           "rms_fixed_cathode_without_cells_with_that_cathode": rms(rows, "fixed_cathode", lambda r: r["geometry"] != "ref_poly"),
           "rms_true_geometry": rms(rows, "true_geometry"),
           "rms_fixed_cathode_by_cathode": {g: rms(rows, "fixed_cathode", lambda r, g=g: r["geometry"] == g) for g in K.GEOMS},
           "cells": rows, "wall_s": time.time() - t0}
    (OUT / "a10_fixed_cathode_control.json").write_text(json.dumps(res, indent=1), encoding="utf-8", newline="\n")
    print({k: res[k] for k in ("rms_fixed_cathode", "rms_true_geometry")})
    return 0


if __name__ == "__main__":
    sys.exit(main())
