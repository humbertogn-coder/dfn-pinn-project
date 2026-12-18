"""Known-truth test of the model-free registration (datasets.register): simulated aged cells.

The finite-volume Li-SPAN solver makes the same aged cells as scripts/lispan_cycle_known_truth.py (a fraction
1 - alpha of the SPAN inactive at constant porosity, series resistance grown from 20 to 30 / 50 / 80 Ohm cm2, and one
state with a kinetic loss only, k0_1 x 0.5).  Each aged discharge is registered on the fresh one:
V(q) ~ V_fresh(q / s) - delta.  Truth: s = alpha, delta = (Z - Z_fresh) x current density.  No network is used.

    python report/explore/register_known_truth.py --workers 2

Output: report/explore/register_known_truth.json
"""
import argparse
import json
import math
from multiprocessing import Pool
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(HERE))

from datasets import register  # noqa: E402

_W = {}


def _init(v5):
    import torch
    from dfn_pinn.lispan.geo_pinn import load_geo_model
    torch.set_num_threads(1)
    _W["v5"] = load_geo_model(v5)[0]          # only for the parameter set and the chemistry mapping (no network call)


def full_curve(model, x_fresh, geo, alpha, Z_real, k_fac, i_sp):
    from dfn_pinn.lispan.geometry import mass_ratio
    from dfn_pinn.lispan.model import solve
    from dfn_pinn.lispan.params import LiSPANProtocol
    from dfn_pinn.lispan.two_curve import fv_params, m_S_g
    from lispan_cycle_known_truth import degraded_params
    spec = model.chem_inputs
    x = np.array(x_fresh, float)
    x[1 + [s["name"] for s in spec].index("k0_1")] += math.log(k_fac)
    x[-1] = Z_real * 1e-4
    p = degraded_params(fv_params(model.p, spec, x, geo), alpha)
    prot = LiSPANProtocol(current=i_sp * m_S_g(model.p) * mass_ratio(geo["L_cat_um"], geo["f"]), ramp_s=30.0)
    for tol in (1e-6, 1e-5):
        try:
            _, res = solve(p, prot, N_c=20, N_s=10, n_out=1200, rtol=tol)
            return alpha * np.asarray(res["Q_mAh_gS"]), np.asarray(res["V"])
        except (RuntimeError, ValueError, FloatingPointError, np.linalg.LinAlgError):
            continue
    return None


def run(job):
    gname, cid, chem, rate = job
    from dfn_pinn.lispan.chem_pinn import chem_vector
    from dfn_pinn.lispan.geometry import loading_mg_cm2
    from dfn_pinn.lispan.rate_pinn import ONE_C
    from dfn_pinn.lispan.two_curve import m_S_g
    from lispan_cycle_known_truth import GEOMS, STATES
    model = _W["v5"]
    L, f = GEOMS[gname]
    geo = {"L_cat_um": L, "f": f}
    x_fresh = np.array([0.0] + chem_vector(model.chem_inputs, chem) + [0.0, 0.0])
    i_sp = rate * ONE_C / m_S_g(model.p)
    I_real = i_sp * loading_mg_cm2(model.p, L, f)
    t0 = time.time()
    curves = [full_curve(model, x_fresh, geo, a, Z, kf, i_sp) for a, Z, kf in STATES]
    out = {"geometry": gname, "case": cid, "rate": rate, "I_real_mA_cm2": I_real, "states": []}
    ref = curves[0]
    for (alpha, Z, kf), c in zip(STATES[1:], curves[1:]):
        row = {"alpha": alpha, "Z_true": Z, "k0_factor": kf, "dV_true_mV": (Z - STATES[0][1]) * I_real}
        if ref is None or c is None:
            row["error"] = "FV failed"
        else:
            g = register(ref[0], ref[1], c[0], c[1])
            row.update({"q_rel": float(c[0][-1] / ref[0][-1]), **(g or {"error": "no overlap"})})
        out["states"].append(row)
    out["wall_s"] = time.time() - t0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v5", default=str(ROOT / "results" / "lispan_geo_runs" / "geo_v5_warm_s0" / "best.pt"))
    ap.add_argument("--design", default=str(ROOT / "configs" / "lispan_chem_design_v3.json"))
    ap.add_argument("--geoms", nargs="*", default=["thin", "coin_mid", "thick"])
    ap.add_argument("--cases", nargs="*", default=["p0", "litHao", "litChen"])
    ap.add_argument("--rates", nargs="*", type=float, default=[0.5, 1.0])
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    design = json.loads(Path(a.design).read_text())
    chems = {}
    for c in design["eval_cases"]:
        chems.setdefault(c["id"].split("_")[0], c["chem"])
    jobs = [(g, c, chems[c], r) for g in a.geoms for c in a.cases for r in a.rates]
    t0 = time.time()
    with Pool(a.workers, initializer=_init, initargs=(a.v5,)) as pool:
        res = []
        for r in pool.imap_unordered(run, jobs):
            res.append(r)
            print(r["geometry"], r["case"], r["rate"], " | ".join(
                f"a {s['alpha']:.2f} s {s.get('s', float('nan')):.3f} dV {s.get('dV_mV', float('nan')):+.0f}/{s['dV_true_mV']:+.0f}"
                for s in r["states"]), f"({r['wall_s']:.0f} s)", flush=True)
    (HERE / "register_known_truth.json").write_text(json.dumps({"results": res, "wall_s": time.time() - t0}, indent=1))
    print("written", HERE / "register_known_truth.json")


if __name__ == "__main__":
    main()
