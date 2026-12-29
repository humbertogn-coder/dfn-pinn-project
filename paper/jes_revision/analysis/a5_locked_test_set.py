"""JES revision, analysis 5: a new, locked test set for the surrogate (audit item C05).

The 72 "test" discharges of the design were not used in training, but the run that is used (warm start, seed 0) was
chosen among four runs after their errors on those 72 cases had been seen.  Here 60 new conditions are drawn at random
inside the trained domain (chemistry box, geometry, rate; seed fixed below), solved with the finite-volume solver on
the grid of the evaluation references (40 x 20), and all four stored checkpoints are evaluated on them without any
further choice.  Writes paper/jes_revision/results/a5_locked_test_set.json and the references under
data/lispan_geo_refs/jes_locked_test/.

    python paper/jes_revision/analysis/a5_locked_test_set.py --workers 2
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "paper" / "jes_revision" / "results"
SEED = 20261218
N = 60


def cases():
    from dfn_pinn.lispan.geometry import in_domain, transport_load
    from dfn_pinn.lispan.params import LiSPANParams
    design = json.loads((ROOT / "configs" / "lispan_geo_design_v5.json").read_text(encoding="utf-8"))
    spec, gspec = design["spec"], design["geo_spec"]
    p0 = LiSPANParams()
    rng = np.random.default_rng(SEED)
    out = []
    while len(out) < N:
        chem = {s["name"]: float(s["lo"] + (s["hi"] - s["lo"]) * rng.random()) for s in spec}
        g = {s["name"]: float(s["lo"] + (s["hi"] - s["lo"]) * rng.random()) for s in gspec}
        rate = float(math.exp(math.log(design["rate_min"]) + (math.log(design["rate_max"]) - math.log(design["rate_min"])) * rng.random()))
        L = math.exp(g["lnL_cat"])
        if not in_domain(p0, rate, L, g["f"]):
            continue
        cid = f"locked{len(out):02d}"
        out.append({"id": cid, "rate": rate, "chem": chem, "geo": g, "L_cat_um": L, "theta_A_m": transport_load(p0, rate, L, g["f"]),
                    "select": False, "ref": f"data/lispan_geo_refs/jes_locked_test/{cid}.npz"})
    return design, out


def job(a):
    import lispan_geo_design as G
    return G.ref_job(a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    design, cs = cases()
    t0 = time.time()
    with Pool(a.workers) as pool:
        for cid, msg, wall in pool.imap_unordered(job, [(c, design["spec"]) for c in cs]):
            print(cid, msg[:40], round(wall), flush=True)
    import torch
    from dfn_pinn.lispan.geo_pinn import evaluate_geo, load_geo_model
    torch.set_num_threads(2)
    loaded = {}
    for c in cs:
        p = ROOT / c["ref"]
        if p.exists():
            z = np.load(p, allow_pickle=True)
            loaded[c["id"]] = {**c, "ref": {"t": z["t"], "V": z["V"]}}
    res = {"seed": SEED, "n_drawn": N, "n_solved": len(loaded), "runs": {}, "cases": [{k: v for k, v in c.items() if k != "ref"} for c in cs]}
    for run in ("geo_v5_warm_s0", "geo_v5_warm_s1", "geo_v5_s0", "geo_v5_s1"):
        m = load_geo_model(str(ROOT / "results" / "lispan_geo_runs" / run / "best.pt"))[0]
        e = evaluate_geo(m, loaded)
        per = {cid: e[f"V_rmse_out_mV@{cid}"] for cid in loaded}
        th = np.array([loaded[c]["theta_A_m"] for c in loaded]); v = np.array([per[c] for c in loaded])
        va = np.array([e[f"V_rmse_mV@{c}"] for c in loaded])
        res["runs"][run] = {"mean_mV": float(v.mean()), "median_mV": float(np.median(v)), "max_mV": float(v.max()),
                            "share_below_2mV": float((v < 2).mean()), "share_below_5mV": float((v < 5).mean()),
                            "mean_theta_le_0.006": float(v[th <= 0.006].mean()), "n_theta_le_0.006": int((th <= 0.006).sum()),
                            "mean_theta_gt_0.006": float(v[th > 0.006].mean()) if (th > 0.006).any() else None,
                            "end_shift_max_pct": float(max(e[f"cliff_shift_pct@{c}"] for c in loaded)), "per_case": per,
                            # the values above leave out the points within 1 % of the discharge time of a steep voltage
                            # drop (chem_pinn.cliff_metrics); below, every point after the first 100 s is counted
                            "cases_above_5mV": int((v > 5).sum()),
                            "all_points": {"mean_mV": float(va.mean()), "median_mV": float(np.median(va)), "max_mV": float(va.max()),
                                           "share_below_2mV": float((va < 2).mean()), "cases_above_5mV": int((va > 5).sum()),
                                           "mean_theta_le_0.006": float(va[th <= 0.006].mean()),
                                           "mean_theta_gt_0.006": float(va[th > 0.006].mean()) if (th > 0.006).any() else None,
                                           "lowest_theta_above_5mV": float(th[va > 5].min()) if (va > 5).any() else None,
                                           "per_case": {cid: e[f"V_rmse_mV@{cid}"] for cid in loaded}}}
        print(run, {k: (round(x, 2) if isinstance(x, float) else x) for k, x in res["runs"][run].items() if k != "per_case"}, flush=True)
    res["wall_s"] = time.time() - t0
    (OUT / "a5_locked_test_set.json").write_text(json.dumps(res, indent=1), encoding="utf-8", newline="\n")
    print("written")


if __name__ == "__main__":
    main()
