"""Known-truth test of network v5 (geometry inputs) against network v4 on the same FV curves.

FV discharges of a KNOWN chemistry are generated in several v5 cells (scaled cathode + the fixed 25 um polyolefin
separator, geometry.polyolefin_cell), converted to specific capacity / specific current like literature data and fitted
three ways with the two-curve tool:
  v5_true   network v5 with the true geometry (L_cat, f)
  v5_load   network v5 with the right sulfur loading but the default density f = 3 (L_cat from the loading): what a
            SPAN-DB cell that reports only its loading would get
  v4        network v4 (fixed Simanjuntak test cell; no geometry input), as SPAN-DB was fitted so far
The fitted parameters minus the truth are the bias; the blind predictions of the middle currents show whether it is
visible.  Truth: w_S = 1 (data per g S), d = 0, Z_CC = 20 Ohm cm2 (per real electrode area), chemistry of the v3
design's evaluation cases.

    python scripts/lispan_geo_known_truth.py --workers 2
    python scripts/lispan_geo_known_truth.py --geoms coin_mid --cases p0 --workers 1

Output: results/lispan/geometry/known_truth_v5_<rates>.json; errors in the tool's sd units (w_S, b, k0 in %, dU0 and d in
mV, Z_CC in Ohm cm2).  docs/GEOMETRY.md "Network v5 results".
"""

import argparse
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

from dfn_pinn.lispan.chem_pinn import chem_vector, load_chem_model  # noqa: E402
from dfn_pinn.lispan.geo_pinn import load_geo_model  # noqa: E402
from dfn_pinn.lispan.geometry import in_domain, loading_mg_cm2, mass_ratio  # noqa: E402
from dfn_pinn.lispan.model import solve  # noqa: E402
from dfn_pinn.lispan.params import LiSPANParams, LiSPANProtocol  # noqa: E402
from dfn_pinn.lispan.rate_pinn import ONE_C  # noqa: E402
from dfn_pinn.lispan.two_curve import Curve, TwoCurveFit, fv_params, m_S_g, network_sd_for  # noqa: E402

V5 = ROOT / "results" / "lispan_geo_runs" / "geo_v5_warm_s0" / "best.pt"
V4 = ROOT / "results" / "lispan_chem_runs" / "chem_v4_warm_salt_s0" / "final.pt"
OUT = ROOT / "results" / "lispan" / "geometry"

# name: (L_cat [um], f); loading = 0.767 f L / 100 mg S/cm2
GEOMS = {
    "ref_poly": (100.0, 1.0),     # the v4 cathode with a polyolefin separator (0.77 mg S/cm2)
    "thin": (30.0, 2.0),          # 0.46 mg S/cm2
    "coin_mid": (67.0, 3.0),      # 1.54 (same cell as scripts/lispan_geometry_bias.py)
    "coin_high": (75.0, 4.0),     # 2.30 (same cell as scripts/lispan_geometry_bias.py)
    "thick": (140.0, 3.0),        # 3.22
}
F_PRIOR = 3.0
_W = {}


def _init(v5, v4):
    torch.set_num_threads(1)
    _W["v5"] = load_geo_model(v5)[0]
    _W["v4"] = load_chem_model(v4)[0]
    _W["sd5"] = network_sd_for(v5)
    _W["sd4"] = network_sd_for(v4)


def scale(name):
    if name == "d" or name.startswith("dU0_"):
        return 1e3
    if name == "Z_CC":
        return 1e4
    return 100.0


def fit_one(model, curves, x_true, a, geo=None, sd=None, predict=()):
    fit = TwoCurveFit(model, curves, network_sd=sd, geo=geo)
    rep = fit.report(fit.fit(a["starts"], 0))
    x = np.asarray(rep["x"])
    err = {n: scale(n) * (x[j] - x_true[j]) for j, n in enumerate(fit.names)}
    preds = {}
    for c in predict:
        try:
            V, T_max = fit.predict(x, c.i_sp, c.q)
        except ValueError as e:
            preds[c.label] = {"error": str(e)}
            continue
        ok = np.isfinite(V)
        if ok.sum() >= 5:
            preds[c.label] = {"rms_mV": 1e3 * float(np.sqrt(np.mean((V[ok] - c.V[ok]) ** 2))), "T_max": float(T_max)}
    return {"params": rep["params"], "sd_total": rep["sd_total"], "rms_mV": rep["rms_mV"], "T_max": rep["T_max"],
            "flags": [f["flag"] + (f" {f['param']}" if "param" in f else "") for f in rep["flags"] if f["level"] != "info"],
            "err": err, "predictions": preds, "geo": rep.get("geo")}


def run(job):
    a, gname, cid, chem = job
    v5 = _W["v5"]
    spec = v5.chem_inputs
    L, f = GEOMS[gname]
    geo = {"L_cat_um": L, "f": f}
    x_true = np.array([0.0] + chem_vector(spec, chem) + [0.0, a["Z"]])
    p_ref = LiSPANParams()
    p_geo = fv_params(v5.p, spec, x_true, geo)
    load = loading_mg_cm2(p_ref, L, f)
    out = {"geometry": gname, "case": cid, "L_cat_um": L, "f": f, "loading_mg_cm2": load, "curves": {}, "fits": {}}
    t0 = time.time()
    data = {}
    for r in sorted(set(a["rates"]) | set(a["predict"])):
        if not in_domain(p_ref, r, L, f):
            out["curves"][f"{r:g}"] = {"outside_domain": True}
            continue
        i_sp = r * ONE_C / m_S_g(v5.p)                      # A/g S: the model C-rate per gram of sulfur
        prot = LiSPANProtocol(current=i_sp * m_S_g(v5.p) * mass_ratio(L, f), ramp_s=30.0)
        res = None
        for tol in (1e-6, 1e-5):
            try:
                _, res = solve(p_geo, prot, N_c=20, N_s=10, n_out=1200, rtol=tol)
                break
            except (RuntimeError, ValueError, FloatingPointError, np.linalg.LinAlgError):
                res = None
        if res is None:
            out["curves"][f"{r:g}"] = {"failed": True}
            continue
        Q, V = np.asarray(res["Q_mAh_gS"]), np.asarray(res["V"])
        q = np.linspace(max(15.0, i_sp * 100.0 / 3.6), a["frac"] * Q[-1], a["n_points"])
        data[r] = Curve(i_sp, q, np.interp(q, Q, V), f"{r:g} C")
        out["curves"][f"{r:g}"] = {"Q_end": float(Q[-1]), "V_mid": float(np.interp(0.5 * Q[-1], Q, V))}
    out["fv_s"] = time.time() - t0
    if any(r not in data for r in a["rates"]):
        out["error"] = "FV failed or outside the domain at a calibration rate"
        return out
    cal = [data[r] for r in a["rates"]]
    pred = [data[r] for r in a["predict"] if r in data]
    L_load = 100.0 * mass_ratio(L, f) / F_PRIOR
    variants = {"v5_true": (_W["v5"], geo, _W["sd5"]),
                "v5_load": (_W["v5"], {"L_cat_um": L_load, "f": F_PRIOR}, _W["sd5"]),
                "v4": (_W["v4"], None, _W["sd4"])}
    for name, (model, g, sd) in variants.items():
        if name == "v5_load" and abs(f - F_PRIOR) < 1e-9:
            out["fits"][name] = {"same_as": "v5_true"}
            continue
        t1 = time.time()
        try:
            out["fits"][name] = fit_one(model, cal, x_true, a, g, sd, pred)
        except ValueError as e:
            out["fits"][name] = {"error": str(e)}
        out["fits"][name]["wall_s"] = time.time() - t1
    out["wall_s"] = time.time() - t0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v5", default=str(V5))
    ap.add_argument("--v4", default=str(V4))
    ap.add_argument("--design", default=str(ROOT / "configs" / "lispan_chem_design_v3.json"))
    ap.add_argument("--geoms", nargs="*", default=list(GEOMS))
    ap.add_argument("--cases", nargs="*", default=["p0", "litHao", "litChen", "litSpan300"])
    ap.add_argument("--rates", nargs=2, type=float, default=[0.2, 2.0])
    ap.add_argument("--predict", nargs="*", type=float, default=[0.5, 1.0])
    ap.add_argument("--Z", type=float, default=0.002)
    ap.add_argument("--frac", type=float, default=0.90)
    ap.add_argument("--n-points", type=int, default=80)
    ap.add_argument("--starts", type=int, default=8)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    design = json.loads(Path(a.design).read_text())
    chems = {}
    for c in design["eval_cases"]:
        chems.setdefault(c["id"].split("_")[0], c["chem"])
    cfg = {"rates": a.rates, "predict": a.predict, "Z": a.Z, "frac": a.frac, "n_points": a.n_points, "starts": a.starts}
    jobs = [(cfg, g, cid, chems[cid]) for g in a.geoms for cid in a.cases]
    out = Path(a.json) if a.json else OUT / f"known_truth_v5_{'+'.join(f'{r:g}' for r in a.rates)}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = []
    with Pool(a.workers, initializer=_init, initargs=(a.v5, a.v4)) as pool:
        for r in pool.imap_unordered(run, jobs):
            res.append(r)
            if "error" in r:
                print(f"{r['geometry']:9s} {r['case']:10s} {r['error']}", flush=True)
            else:
                for name, ft in r["fits"].items():
                    if "err" not in ft:
                        print(f"{r['geometry']:9s} {r['case']:10s} {name:7s} {ft.get('error', ft.get('same_as', ''))}", flush=True)
                        continue
                    e = ft["err"]
                    print(f"{r['geometry']:9s} {r['case']:10s} {name:7s} rms {ft['rms_mV']:5.1f} | w_S {e['w_S']:+6.1f}% "
                          f"dU0_2 {e['dU0_2']:+6.1f} dU0_3rel2 {e['dU0_3rel2']:+6.1f} b_12 {e['b_12']:+5.1f}% "
                          f"b_3 {e['b_3']:+5.1f}% k0_1 {e['k0_1']:+5.0f}% d {e['d']:+5.1f} Z {e['Z_CC']:+6.1f} | pred "
                          + ", ".join(f"{k} {v['rms_mV']:.1f}" for k, v in ft["predictions"].items() if "rms_mV" in v)
                          + f" | {','.join(ft['flags']) or '-'} ({ft['wall_s']:.0f} s)", flush=True)
            out.write_text(json.dumps({"args": vars(a), "geometries": {g: GEOMS[g] for g in a.geoms}, "f_prior": F_PRIOR,
                                       "results": res, "wall_s": time.time() - t0}, indent=1, default=float))
    print("written", out, f"({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
