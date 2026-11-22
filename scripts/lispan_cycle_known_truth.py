"""Known-truth test of the per-cycle fits (docs/SPANDB_CYCLES.md): can network v5, with the chemistry fixed, recover the
loss of active sulfur and the growth of the series resistance from one discharge curve per cycle?

Truth (FV solver, v5 polyolefin cell of a given cathode thickness L and SPAN scale factor f): a cell that has lost a
fraction 1 - alpha of its active SPAN at constant porosity (the inactive SPAN still fills its volume): c_S4,0, c_ref
and a_SPAN0 x alpha, eps_SPAN and eps_CB unchanged.  The real current density is that of the fresh cell (the same
specific current per gram of the original sulfur); capacities are per gram of the original sulfur, so the true w_S is
alpha.  The real series resistance Z grows from state to state; one state also loses kinetics (k0_1 x 0.5).

Fits (one curve per state; chemistry inputs and Z_CC fixed at the fresh values; w_S and the shift d free, as
scripts/lispan_spandb_cycles.py): the polarization growth dV = -(d - d_fresh) is compared with the true
dZ x I_real, and w_S / w_S,fresh with alpha.
  fixed_geo   the network cell keeps the fresh geometry (L, f).  The model C-rate per active sulfur is right
              (r = i m / w_S) but the model current density is (w_ref / w_S) x the real one
  scaled_f    the network cell keeps L and scales f by w_S / w_geo (one correction iteration): current density and
              active sulfur right, porosity too high (the inactive SPAN is removed from the volume)
  +k0         the same two with k0_1 free as well (can a kinetic loss be told from a resistance growth?)
  chem_err    scaled_f (and +k0) with the chemistry off by about one network sd (dU0_2 +3 mV, k0_1 x 1.15, b_12 x 1.05),
              as a chemistry from a rate fit would be: do the per-cycle CHANGES survive?

    python scripts/lispan_cycle_known_truth.py --workers 2
    python scripts/lispan_cycle_known_truth.py --geoms coin_mid --cases p0 --rates 0.5 --workers 1

Output: results/lispan/cycles/known_truth_cycles.json.
"""

import argparse
from dataclasses import replace
import json
import math
from multiprocessing import Pool
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np  # noqa: E402
import torch  # noqa: E402

from dfn_pinn.lispan.chem_pinn import chem_vector  # noqa: E402
from dfn_pinn.lispan.geo_pinn import load_geo_model  # noqa: E402
from dfn_pinn.lispan.geometry import loading_mg_cm2, mass_ratio  # noqa: E402
from dfn_pinn.lispan.model import solve  # noqa: E402
from dfn_pinn.lispan.params import LiSPANProtocol  # noqa: E402
from dfn_pinn.lispan.rate_pinn import ONE_C  # noqa: E402
from dfn_pinn.lispan.two_curve import Curve, fv_params, m_S_g  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from lispan_spandb_cycles import cycle_fit  # noqa: E402

V5 = ROOT / "results" / "lispan_geo_runs" / "geo_v5_warm_s0" / "best.pt"
OUT = ROOT / "results" / "lispan" / "cycles"
GEOMS = {"thin": (30.0, 2.0), "coin_mid": (67.0, 3.0), "thick": (140.0, 3.0)}
# (alpha, Z_real [Ohm cm2], k0_1 factor): fresh, three aged states, and one state with a kinetic loss
STATES = [(1.0, 20.0, 1.0), (0.9, 30.0, 1.0), (0.75, 50.0, 1.0), (0.6, 80.0, 1.0), (0.75, 20.0, 0.5)]
CHEM_ERR = {"dU0_2": 0.003, "k0_1": math.log(1.15), "b_12": math.log(1.05)}
_W = {}


def _init(v5):
    torch.set_num_threads(1)
    _W["v5"] = load_geo_model(v5)[0]


def degraded_params(p, alpha):
    """FV cell with a fraction 1 - alpha of its SPAN inactive at constant porosity."""
    return replace(p, c_init=(alpha * p.c_init[0],) + tuple(p.c_init[1:]), c_ref=tuple(alpha * c for c in p.c_ref),
                   a_SPAN0=alpha * p.a_SPAN0)


def fv_state(model, x_fresh, geo, alpha, Z_real, k_fac, i_sp, a):
    """FV discharge of a degraded state at specific current i_sp [A/g of the original S]: Curve or None."""
    spec = model.chem_inputs
    x = np.array(x_fresh, float)
    j_k = 1 + [s["name"] for s in spec].index("k0_1")
    x[j_k] += math.log(k_fac)
    x[-1] = Z_real * 1e-4
    p = degraded_params(fv_params(model.p, spec, x, geo), alpha)
    prot = LiSPANProtocol(current=i_sp * m_S_g(model.p) * mass_ratio(geo["L_cat_um"], geo["f"]), ramp_s=30.0)
    for tol in (1e-6, 1e-5):
        try:
            _, res = solve(p, prot, N_c=20, N_s=10, n_out=1200, rtol=tol)
            break
        except (RuntimeError, ValueError, FloatingPointError, np.linalg.LinAlgError):
            res = None
    if res is None:
        return None
    Q, V = alpha * np.asarray(res["Q_mAh_gS"]), np.asarray(res["V"])      # per g of the original sulfur
    q = np.linspace(max(15.0, i_sp * 100.0 / 3.6) * alpha, a["frac"] * Q[-1], a["n_points"])
    return Curve(i_sp, q, np.interp(q, Q, V), f"alpha {alpha:g}")


def run(job):
    a, gname, cid, chem, rate = job
    model = _W["v5"]
    spec = model.chem_inputs
    L, f = GEOMS[gname]
    geo = {"L_cat_um": L, "f": f}
    theta = chem_vector(spec, chem)
    x_fresh = np.array([0.0] + theta + [0.0, 0.0])
    i_sp = rate * ONE_C / m_S_g(model.p)
    out = {"geometry": gname, "case": cid, "rate": rate, "L_cat_um": L, "f": f, "states": []}
    t0 = time.time()
    curves = []
    for alpha, Z, kf in STATES:
        c = fv_state(model, x_fresh, geo, alpha, Z, kf, i_sp, a)
        curves.append(c)
    out["fv_s"] = time.time() - t0
    names = [s["name"] for s in spec]
    chem_fixed = {n: (math.exp(v) if n in ("b_12", "b_3", "k0_1") else v) for n, v in zip(names, theta)}
    chem_bad = dict(chem_fixed)
    for n, dv in CHEM_ERR.items():
        chem_bad[n] = chem_bad[n] * math.exp(dv) if n in ("b_12", "b_3", "k0_1") else chem_bad[n] + dv
    variants = {"fixed_geo": ("fixed", chem_fixed, False), "scaled_f": ("scaled", chem_fixed, False),
                "fixed_geo+k0": ("fixed", chem_fixed, True), "scaled_f+k0": ("scaled", chem_fixed, True),
                "chem_err": ("scaled", chem_bad, False), "chem_err+k0": ("scaled", chem_bad, True)}
    geo_ref = {"L_cat_um": L, "f": f, "w_geo": 1.0}
    Z0 = STATES[0][1]
    I_real = i_sp * loading_mg_cm2(model.p, L, f)          # A/g x mg S/cm2 = mA/cm2 (real = fresh current density)
    out["I_real_mA_cm2"] = I_real
    for (alpha, Z, kf), c in zip(STATES, curves):
        row = {"alpha": alpha, "Z_true": Z, "k0_factor": kf, "fits": {}}
        if c is None:
            row["error"] = "FV failed"
            out["states"].append(row)
            continue
        row["Q_end"] = float(c.q[-1] / a["frac"])
        for vn, (mode, chem_v, free_k) in variants.items():
            fixed = {**chem_v, "Z_CC": Z0 * 1e-4}
            if free_k:
                fixed.pop("k0_1")
            try:
                r = cycle_fit(model, c, fixed, geo_ref, mode, starts=a["starts"])
            except ValueError as e:
                row["fits"][vn] = {"error": str(e)}
                continue
            row["fits"][vn] = {k: r[k] for k in ("w_S", "d_mV", "k0_1", "rms_mV", "T_max", "geo", "flags")}
        row["dV_true_mV"] = (Z - Z0) * I_real
        out["states"].append(row)
    ref = out["states"][0].get("fits", {})
    for row in out["states"]:
        for vn, ft in row.get("fits", {}).items():
            if "w_S" in ft and "w_S" in ref.get(vn, {}):
                ft["w_rel"] = ft["w_S"] / ref[vn]["w_S"]
                ft["dV_mV"] = -(ft["d_mV"] - ref[vn]["d_mV"])
                ft["k0_rel"] = ft["k0_1"] / ref[vn]["k0_1"]
    out["wall_s"] = time.time() - t0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v5", default=str(V5))
    ap.add_argument("--design", default=str(ROOT / "configs" / "lispan_chem_design_v3.json"))
    ap.add_argument("--geoms", nargs="*", default=list(GEOMS))
    ap.add_argument("--cases", nargs="*", default=["p0", "litHao", "litChen"])
    ap.add_argument("--rates", nargs="*", type=float, default=[0.5])
    ap.add_argument("--frac", type=float, default=0.90)
    ap.add_argument("--n-points", type=int, default=80)
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    design = json.loads(Path(a.design).read_text())
    chems = {}
    for c in design["eval_cases"]:
        chems.setdefault(c["id"].split("_")[0], c["chem"])
    cfg = {"frac": a.frac, "n_points": a.n_points, "starts": a.starts}
    jobs = [(cfg, g, cid, chems[cid], r) for g in a.geoms for cid in a.cases for r in a.rates]
    out = Path(a.json) if a.json else OUT / "known_truth_cycles.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    t0, res = time.time(), []
    with Pool(a.workers, initializer=_init, initargs=(a.v5,)) as pool:
        for r in pool.imap_unordered(run, jobs):
            res.append(r)
            ref = r["states"][0]["fits"]
            for s in r["states"]:
                line = [f"{r['geometry']:8s} {r['case']:8s} {r['rate']:g}C a {s['alpha']:.2f} dVtrue {s.get('dV_true_mV', 0):+5.1f} k {s['k0_factor']:.1f} |"]
                for vn, ft in s.get("fits", {}).items():
                    if "w_S" not in ft or "w_S" not in ref.get(vn, {}):
                        line.append(f"{vn} -")
                        continue
                    line.append(f"{vn} w {ft['w_rel']:.3f} dV {ft['dV_mV']:+5.1f}"
                                + (f" k {ft['k0_rel']:.2f}" if "+k0" in vn else "") + f" ({ft['rms_mV']:.1f})")
                print(" ".join(line), flush=True)
            out.write_text(json.dumps({"args": vars(a), "states": STATES, "geometries": {g: GEOMS[g] for g in a.geoms},
                                       "results": res, "wall_s": time.time() - t0}, indent=1, default=float))
    print("written", out, f"({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
