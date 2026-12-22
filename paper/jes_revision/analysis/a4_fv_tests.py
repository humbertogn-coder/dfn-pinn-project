"""JES revision, analysis 4: tests with the finite-volume solver of the adapted Li-SPAN model.

(1) Mesh and tolerance convergence at three transport regimes (numerical error of the reference solver).
(2) Stress tests of the reference-curve registration with simulated curves of known perturbation: series resistance,
    inactive fraction, kinetics, step potential and slope, electrolyte transport, and four constructed cases (pure
    scaling, pure shift, truncation of the discharge, raised cut-off), plus voltage noise and capacity-axis error.
Only the solver and datasets.register are used; the network is loaded for its parameter set and chemistry mapping.

    python paper/jes_revision/analysis/a4_fv_tests.py --workers 2
Writes paper/jes_revision/results/a4_fv_tests.json.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import replace
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "report" / "explore"))
OUT = ROOT / "paper" / "jes_revision" / "results"
V5 = ROOT / "results" / "lispan_geo_runs" / "geo_v5_warm_s0" / "best.pt"
CHEMS = {"nominal": {}, "litChen": None}       # litChen is read from the design file
_W = {}


def _init():
    import torch
    from dfn_pinn.lispan.geo_pinn import load_geo_model
    torch.set_num_threads(1)
    _W["m"] = load_geo_model(str(V5))[0]
    d = json.loads((ROOT / "configs" / "lispan_chem_design_v3.json").read_text(encoding="utf-8"))
    ch = {}
    for c in d.get("eval_cases", []):
        ch.setdefault(c["id"].split("_")[0], c["chem"])
    _W["chems"] = ch


def build(chem, geo, Z=20.0, alpha=1.0, k_fac=1.0, dchem=None, transport=None):
    from dfn_pinn.lispan.chem_pinn import chem_vector
    from dfn_pinn.lispan.two_curve import fv_params
    from lispan_cycle_known_truth import degraded_params
    m = _W["m"]
    spec = m.chem_inputs
    names = [s["name"] for s in spec]
    x = np.array([0.0] + chem_vector(spec, chem) + [0.0, Z * 1e-4])
    x[1 + names.index("k0_1")] += math.log(k_fac)
    for k, v in (dchem or {}).items():
        x[1 + names.index(k)] += v
    p = degraded_params(fv_params(m.p, spec, x, geo), alpha)
    for k, fac in (transport or {}).items():
        p = replace(p, **{k: getattr(p, k) * fac})
    return p


def curve(p, geo, rate, alpha=1.0, N=(20, 10), rtol=1e-6, n_out=1200, v_min=None):
    from dfn_pinn.lispan.geometry import mass_ratio
    from dfn_pinn.lispan.model import solve
    from dfn_pinn.lispan.params import LiSPANProtocol
    from dfn_pinn.lispan.rate_pinn import ONE_C
    from dfn_pinn.lispan.two_curve import m_S_g
    m = _W["m"]
    i_sp = rate * ONE_C / m_S_g(m.p)
    kw = {} if v_min is None else {"V_min": v_min}
    prot = LiSPANProtocol(current=i_sp * m_S_g(m.p) * mass_ratio(geo["L_cat_um"], geo["f"]), ramp_s=30.0, **kw)
    t0 = time.time()
    _, res = solve(p, prot, N_c=N[0], N_s=N[1], n_out=n_out, rtol=rtol)
    return alpha * np.asarray(res["Q_mAh_gS"]), np.asarray(res["V"]), time.time() - t0


def current_A_m2(geo, rate):
    """Current density of the scaled cell [A m-2] at a C-rate of the model: ONE_C (A m-2 of the reference cell) times
    the sulfur mass of the scaled cell relative to the reference cell.  Equal to i_sp [A per g S] x loading [g S m-2]."""
    from dfn_pinn.lispan.geometry import mass_ratio
    from dfn_pinn.lispan.rate_pinn import ONE_C
    return float(rate * ONE_C * mass_ratio(geo["L_cat_um"], geo["f"]))


def theta(geo, rate):
    """Transport load Theta = I L / porosity^1.5 [A m-1] (geometry.transport_load: porosity of the cathode at scale
    factor f, not the Li2S volume fraction eps_L0 used by mistake in the first version of this script)."""
    from dfn_pinn.lispan.geometry import transport_load
    m = _W["m"]
    return float(transport_load(m.p, rate, geo["L_cat_um"], geo["f"])), current_A_m2(geo, rate)


# ------------------------------------------------------------------------------------------------ (1) convergence
def conv_job(job):
    name, geo, rate = job
    p = build(_W["chems"].get("p0", {}), geo)
    out = {"case": name, "geo": geo, "rate": rate}
    out["theta_A_m"], out["I_A_m2"] = theta(geo, rate)
    runs = {}
    for tag, N, rtol in (("20x10", (20, 10), 1e-6), ("40x20", (40, 20), 1e-6), ("80x40", (80, 40), 1e-6), ("20x10_rtol1e-8", (20, 10), 1e-8)):
        try:
            q, v, w = curve(p, geo, rate, N=N, rtol=rtol)
            runs[tag] = (q, v, w)
        except Exception as exc:                                    # noqa: BLE001
            out[tag] = {"error": repr(exc)[:120]}
    ref = runs.get("80x40")
    for tag, (q, v, w) in runs.items():
        rec = {"Q_end": float(q[-1]), "wall_s": float(w)}
        if ref is not None and tag != "80x40":
            qq = np.linspace(0.02 * ref[0][-1], 0.95 * min(q[-1], ref[0][-1]), 300)
            dv = np.interp(qq, q, v) - np.interp(qq, ref[0], ref[1])
            rec["rms_vs_80x40_mV"] = float(1e3 * np.sqrt(np.mean(dv ** 2)))
            rec["max_vs_80x40_mV"] = float(1e3 * np.max(np.abs(dv)))
            rec["Q_end_rel_diff_pct"] = float(100 * (q[-1] / ref[0][-1] - 1))
        out[tag] = rec
    return out


# ------------------------------------------------------------------------------------------------ (2) stress tests
def reg_row(ref, cur, truth):
    from datasets import register
    g = register(ref[0], ref[1], cur[0], cur[1])
    row = dict(truth)
    row["q_rel"] = float(cur[0][-1] / ref[0][-1])
    if g is None:
        row["error"] = "no overlap"
        return row
    F_obs = 1 - row["q_rel"]
    row.update({"s": g["s"], "delta_mV": g["dV_mV"], "rms_mV": g["rms_mV"], "x": g["x_delta"], "F_obs": F_obs,
                "F_scale": 1 - g["s"], "F_cut": g["s"] * (1 - g["x_delta"]), "r_bal": F_obs - (1 - g["s"]) - g["s"] * (1 - g["x_delta"])})
    row["share_scale"] = row["F_scale"] / F_obs if abs(F_obs) > 0.02 else None
    return row


def stress_job(job):
    gname, geo, cname, rate = job
    chem = _W["chems"].get(cname, {})
    from dfn_pinn.lispan.geometry import loading_mg_cm2
    from dfn_pinn.lispan.rate_pinn import ONE_C
    from dfn_pinn.lispan.two_curve import m_S_g
    m = _W["m"]
    # i_sp = rate ONE_C / m_S_g is in A per g S, and A g-1 x mg cm-2 = mA cm-2 (the first version multiplied by a
    # further 1e-3, so I_mA_cm2 and dV_IR_mV were stored 1000 times too small; the solver current was always right)
    I_mA_cm2 = rate * ONE_C / m_S_g(m.p) * loading_mg_cm2(m.p, geo["L_cat_um"], geo["f"])
    assert abs(I_mA_cm2 - current_A_m2(geo, rate) / 10.0) < 1e-9 * max(1.0, I_mA_cm2)
    out = {"geometry": gname, "chem": cname, "rate": rate, "I_mA_cm2": float(I_mA_cm2), "rows": []}
    ref = curve(build(chem, geo), geo, rate)[:2]

    def sim(label, kind, truth, **kw):
        alpha = kw.get("alpha", 1.0)
        try:
            cur = curve(build(chem, geo, **kw), geo, rate, alpha=alpha)[:2]
        except Exception as exc:                                    # noqa: BLE001
            out["rows"].append({"scenario": label, "kind": kind, "error": repr(exc)[:100]})
            return None
        r = reg_row(ref, cur, {"scenario": label, "kind": kind, **truth})
        out["rows"].append(r)
        return cur
    # physically simulated perturbations
    for Z in (50.0, 80.0):
        sim(f"series resistance {Z:.0f} (from 20) Ohm cm2", "resistance", {"s_true": 1.0, "dV_IR_mV": (Z - 20.0) * I_mA_cm2}, Z=Z)
    for a in (0.9, 0.75, 0.6):
        sim(f"inactive fraction {1 - a:.2f}", "inactive", {"s_true": a, "dV_IR_mV": 0.0}, alpha=a)
    aged = sim("inactive 0.25 and resistance 50", "inactive+resistance", {"s_true": 0.75, "dV_IR_mV": 30.0 * I_mA_cm2}, alpha=0.75, Z=50.0)
    for kf in (0.5, 0.25, 2.0):
        sim(f"rate constant of step 1 x{kf}", "kinetics", {"s_true": 1.0, "dV_IR_mV": 0.0}, k_fac=kf)
    sim("step 2 potential -30 mV", "potential", {"s_true": 1.0, "dV_IR_mV": 0.0}, dchem={"dU0_2": -0.03})
    sim("step 3 potential -50 mV", "potential", {"s_true": 1.0, "dV_IR_mV": 0.0}, dchem={"dU0_3rel2": -0.05})
    sim("slope of step 3 x1.3", "slope", {"s_true": 1.0, "dV_IR_mV": 0.0}, dchem={"b_3": math.log(1.3)})
    sim("salt diffusivity x0.5", "transport", {"s_true": 1.0, "dV_IR_mV": 0.0}, transport={"D_salt": 0.5})
    sim("electrolyte conductivity x0.5", "transport", {"s_true": 1.0, "dV_IR_mV": 0.0}, transport={"kappa0": 0.5})
    # constructed cases on the fresh curve
    q0, v0 = ref
    for s in (0.6, 0.8, 1.1):
        out["rows"].append(reg_row(ref, (s * q0, v0), {"scenario": f"capacity axis scaled by {s}", "kind": "constructed scale", "s_true": s, "dV_IR_mV": 0.0}))
    for d in (0.03, 0.10):
        keep = (v0 - d) >= v0[-1]
        out["rows"].append(reg_row(ref, (q0[keep], v0[keep] - d), {"scenario": f"uniform shift {1e3 * d:.0f} mV, same cut-off", "kind": "constructed shift",
                                                                   "s_true": 1.0, "dV_IR_mV": 1e3 * d}))
    for frac in (0.8, 0.6):
        keep = q0 <= frac * q0[-1]
        out["rows"].append(reg_row(ref, (q0[keep], v0[keep]), {"scenario": f"discharge stopped at {frac:.0%} of the capacity (profile unchanged)",
                                                               "kind": "truncation", "s_true": 1.0, "dV_IR_mV": 0.0}))
        qd = np.concatenate([q0[keep], [frac * q0[-1] * 1.01]]); vd = np.concatenate([v0[keep], [v0[-1]]])
        out["rows"].append(reg_row(ref, (qd, vd), {"scenario": f"stopped at {frac:.0%} with a sharp drop to the cut-off", "kind": "truncation",
                                                   "s_true": 1.0, "dV_IR_mV": 0.0}))
    for vcut in (1.2, 1.4):
        keep = v0 >= vcut
        out["rows"].append(reg_row(ref, (q0[keep], v0[keep]), {"scenario": f"cut-off raised to {vcut} V", "kind": "cut-off", "s_true": 1.0, "dV_IR_mV": 0.0}))
    # noise and capacity-axis error on one physically aged state
    if aged is not None:
        rng = np.random.default_rng(1)
        for sig in (2.0, 5.0, 10.0):
            ss, dd = [], []
            for _ in range(40):
                r = reg_row((q0, v0 + rng.normal(0, sig * 1e-3, len(v0))), (aged[0], aged[1] + rng.normal(0, sig * 1e-3, len(aged[1]))), {})
                if "s" in r:
                    ss.append(r["s"]); dd.append(r["delta_mV"])
            out["rows"].append({"scenario": f"inactive 0.25 and resistance 50, voltage noise {sig:.0f} mV on both curves (40 draws)", "kind": "noise",
                                "s_true": 0.75, "s": float(np.mean(ss)), "s_sd": float(np.std(ss)), "delta_mV": float(np.mean(dd)), "delta_sd_mV": float(np.std(dd))})
        for e in (0.98, 1.03):
            out["rows"].append(reg_row(ref, (e * aged[0], aged[1]), {"scenario": f"inactive 0.25 and resistance 50, capacity axis of the later curve x{e}",
                                                                     "kind": "axis error", "s_true": 0.75, "dV_IR_mV": 30.0 * I_mA_cm2}))
    return out


STRESS_COLUMNS = ["geometry", "chem", "rate", "scenario", "kind", "s_true", "dV_IR_mV", "q_rel", "s", "delta_mV", "rms_mV", "x", "F_obs",
                  "F_scale", "F_cut", "r_bal", "share_scale", "s_sd", "delta_sd_mV"]


def write_stress_rows(res_s):
    """One row per simulated case of the stress tests (read by make_si_tables.py and make_si_figures.py)."""
    import csv
    with open(OUT / "a4_stress_rows.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=STRESS_COLUMNS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for job in res_s:
            for row in job["rows"]:
                w.writerow({"geometry": job["geometry"], "chem": job["chem"], "rate": job["rate"], **row})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--rows-only", action="store_true", help="rewrite a4_stress_rows.csv from the stored a4_fv_tests.json")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.rows_only:
        write_stress_rows(json.loads((OUT / "a4_fv_tests.json").read_text(encoding="utf-8"))["stress"])
        print("written a4_stress_rows.csv")
        return
    conv = [("low transport load", {"L_cat_um": 30.0, "f": 2.0}, 0.5), ("intermediate", {"L_cat_um": 100.0, "f": 1.5}, 2.0),
            ("high transport load", {"L_cat_um": 140.0, "f": 3.0}, 2.0)]
    stress = [(g, geo, c, r) for g, geo in (("67 um, f = 3", {"L_cat_um": 67.0, "f": 3.0}), ("140 um, f = 3", {"L_cat_um": 140.0, "f": 3.0}))
              for c in ("p0", "litChen") for r in (0.5, 1.0)]
    t0 = time.time()
    with Pool(a.workers, initializer=_init) as pool:
        res_c = pool.map(conv_job, conv)
        print("convergence done", round(time.time() - t0), "s", flush=True)
        res_s = []
        for r in pool.imap_unordered(stress_job, stress):
            res_s.append(r)
            print(r["geometry"], r["chem"], r["rate"], len(r["rows"]), round(time.time() - t0), "s", flush=True)
    order = {(g, c, r): k for k, (g, _, c, r) in enumerate(stress)}
    res_s.sort(key=lambda r: order[(r["geometry"], r["chem"], r["rate"])])      # job order, not completion order
    (OUT / "a4_fv_tests.json").write_text(json.dumps({"convergence": res_c, "stress": res_s, "wall_s": time.time() - t0}, indent=1), encoding="utf-8", newline="\n")
    write_stress_rows(res_s)
    print("written")


if __name__ == "__main__":
    main()
