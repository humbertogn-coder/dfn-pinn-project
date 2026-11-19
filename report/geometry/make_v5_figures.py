"""Figures of the network v5 (geometry) results: docs/GEOMETRY.md "Network v5 results".

    python report/geometry/make_v5_figures.py                 # v5_errors.png (+ v5_known_truth.png if the JSON exists)

v5_errors.png
  a  voltage error outside the cliffs of the 96 evaluation cases vs the transport load Theta = I L / porosity^1.5
     (best.pt of the four runs), with the range of the SPAN-DB calibration currents (f = 3 assumed)
  b  network minus FV along the discharge for the nominal chemistry p0 in the four evaluation cells
  c  training: mean error outside the cliffs of the select / test cases vs step
v5_known_truth.png (results/lispan/geometry/known_truth_v5_0.2+2.json)
  fitted minus true dU0_2, k0_1 and Z for v4, v5 with the true geometry and v5 with the loading only (f = 3)
"""

import json
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
RUNS = ROOT / "results" / "lispan_geo_runs"
FIG = ROOT / "report" / "geometry" / "figures"
NAMES = {"geo_v5_warm_s0": ("warm start s0", "#500000"), "geo_v5_warm_s1": ("warm start s1", "#b5654a"),
         "geo_v5_s0": ("scratch s0", "#2f5d8a"), "geo_v5_s1": ("scratch s1", "#8fb0d0")}
GEO_LABEL = {"g1": "30 µm, f 2 (0.46 mg S/cm²)", "g2": "60 µm, f 4 (1.84)", "g3": "100 µm, f 1.5 (1.15)",
             "g4": "140 µm, f 3 (3.22)"}


def spandb_theta(f=3.0):
    """Theta at the fastest calibration current of SPAN-DB cells with a loading (SPAN Studio export), f assumed."""
    from dfn_pinn.lispan.geometry import mass_ratio, porosity
    from dfn_pinn.lispan.params import LiSPANParams
    data = ROOT.parent / "SPAN_Studio" / "public" / "data"
    if not (data / "cells.json").exists():
        return None
    p = LiSPANParams()
    out = []
    for r in json.loads((data / "cells.json").read_text()):
        load, w = r.get("loading_S_mg_cm2"), (r.get("params") or {}).get("w_S")
        if r.get("rms_mV") is None or not load or not w:
            continue
        c = json.loads((data / "cells" / f"{r['cell']}.json").read_text())
        rmax = max(cv["i_sp"] for cv in c["curves"]) * p.m_S_model * 1e3 / (w * 10.0)
        L = 100.0 * load / (p.m_S_model * 1e2 * f)
        I = 10.0 * rmax * mass_ratio(L, f)
        out.append(I * L * 1e-6 / porosity(p, f) ** 1.5)
    return np.array(out)


def errors_figure():
    import torch
    from dfn_pinn.lispan.chem_pinn import chem_vector
    from dfn_pinn.lispan.geo_pinn import geo_vector, load_geo_model
    design = json.loads((ROOT / "configs" / "lispan_geo_design_v5.json").read_text())
    cases = {c["id"]: c for c in design["eval_cases"]}
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6), gridspec_kw={"width_ratios": [1.15, 1.15, 1]})
    # a
    a = ax[0]
    th_db = spandb_theta()
    if th_db is not None and len(th_db):
        lo, med, hi = np.percentile(th_db, [10, 50, 90])
        a.axvspan(lo, hi, color="#f2c400", alpha=0.18, lw=0)
        a.axvline(med, color="#b38f00", lw=1, ls="--")
        a.text(med * 1.08, 0.06, f"SPAN-DB fastest\ncalibration current\n(10–90 %, median)", fontsize=8, color="#7a6200")
    for run, (lab, col) in NAMES.items():
        m = json.loads((RUNS / run / "best_metrics.json").read_text())
        x = [cases[c]["theta_A_m"] for c in cases]
        y = [max(m[f"V_rmse_out_mV@{c}"], 0.03) for c in cases]
        a.scatter(x, y, s=14 if "warm_s0" in run else 9, color=col, alpha=0.85 if "warm_s0" in run else 0.5, label=lab,
                  zorder=3 if "warm_s0" in run else 2)
    a.axvline(0.03, color="0.3", lw=1)
    a.text(0.0275, 0.06, "domain\nlimit", fontsize=8, ha="right", color="0.3")
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel("transport load Θ = I·L / porosity^1.5  [A/m]")
    a.set_ylabel("network − solver, rms outside cliffs [mV]")
    a.set_title("a  error is set by the transport load", loc="left", fontsize=11)
    a.legend(fontsize=8, loc="upper left", frameon=False)
    a.grid(alpha=0.25, which="both")
    # b
    b = ax[1]
    model = load_geo_model(RUNS / "geo_v5_warm_s0" / "best.pt")[0]
    cols = {"g1": "#8fb0d0", "g3": "#2f5d8a", "g2": "#b5654a", "g4": "#500000"}
    for g in ("g1", "g3", "g2", "g4"):
        for rate, ls in (("2", "-"), ("0.5", ":")):
            cid = f"p0-{g}_{rate}C"
            c = cases[cid]
            ref = np.load(ROOT / c["ref"])
            vals = chem_vector(model.chem_inputs, c["chem"]); gv = geo_vector(c["geo"])
            te = model.window_end(c["rate"], vals, gv)
            keep = ref["t"] <= te
            t = ref["t"][keep]
            T = torch.as_tensor(t / te, dtype=torch.float32).view(-1, 1)
            with torch.no_grad():
                V = model.voltage(T, model.make_z(c["rate"], vals, len(t), gv)).view(-1).numpy()
            e = 1e3 * (V - ref["V"][keep])
            q = ref["Q"][keep] / ref["Q"][-1]
            m_ = t > 100
            b.plot(q[m_], e[m_], ls=ls, color=cols[g], lw=1.6 if rate == "2" else 1.2,
                   label=f"{GEO_LABEL[g]}" if rate == "2" else None)
    b.axhline(0, color="0.4", lw=0.8)
    b.set_xlabel("fraction of the FV capacity")
    b.set_ylabel("network − solver [mV]")
    b.set_title("b  nominal chemistry: solid 2 C, dotted 0.5 C", loc="left", fontsize=11)
    b.legend(fontsize=8, frameon=False, loc="upper right")
    b.set_ylim(-8, 32)
    b.grid(alpha=0.25)
    # c
    c_ = ax[2]
    for run, (lab, col) in NAMES.items():
        h = json.loads((RUNS / run / "history.json").read_text())["evals"]
        st = [e["step"] for e in h]
        c_.plot(st, [e["V_rmse_out_test_mV"] for e in h], color=col, lw=1.6, label=f"{lab}: test")
        c_.plot(st, [e["V_rmse_out_select_mV"] for e in h], color=col, lw=1.0, ls="--")
    c_.set_yscale("log")
    c_.set_xlabel("training step")
    c_.set_ylabel("mean rms outside cliffs [mV]")
    c_.set_title("c  training (solid test, dashed select)", loc="left", fontsize=11)
    c_.legend(fontsize=8, frameon=False)
    c_.grid(alpha=0.25, which="both")
    fig.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "v5_errors.png", dpi=150)
    print("written", FIG / "v5_errors.png")


def known_truth_figure(path):
    d = json.loads(Path(path).read_text())
    geoms = [g for g in d["geometries"]]
    variants = [("v4", "network v4 (fixed test cell)", "#8a8a8a"), ("v5_true", "v5, true geometry", "#500000"),
                ("v5_load", "v5, loading only (f = 3)", "#c9864c")]
    params = [("dU0_2", "ΔU₀,₂ error [mV]"), ("k0_1", "k₀,₁ error [%]"), ("Z_CC", "real-cell Z error [Ω cm²]"), ("d", "d error [mV]")]
    fig, ax = plt.subplots(1, len(params), figsize=(16, 4.2))
    for k, (pn, lab) in enumerate(params):
        a = ax[k]
        for j, (vn, vlab, col) in enumerate(variants):
            for i, g in enumerate(geoms):
                ys = []
                for r in d["results"]:
                    if r["geometry"] != g or "fits" not in r:
                        continue
                    ft = r["fits"].get(vn, {})
                    if ft.get("same_as"):
                        ft = r["fits"][ft["same_as"]]
                    if "err" in ft:
                        e = ft["err"][pn]
                        if vn == "v4" and pn == "Z_CC":   # v4: model-cell Z -> real cell (two_curve.z_cell)
                            z = ft["params"]["Z_CC"] * 1e4 * 0.767 / (ft["params"]["w_S"] * r["loading_mg_cm2"])
                            e = z - d["args"]["Z"] * 1e4
                        ys.append(e)
                if ys:
                    x = i + (j - 1) * 0.26
                    a.scatter([x] * len(ys), ys, s=16, color=col, label=vlab if i == 0 and k == 0 else None, zorder=3)
                    a.plot([x - 0.1, x + 0.1], [np.mean(ys)] * 2, color=col, lw=2)
        a.axhline(0, color="0.4", lw=0.8)
        a.set_xticks(range(len(geoms)))
        a.set_xticklabels([f"{g}\n{d['geometries'][g][0]:g} µm, f {d['geometries'][g][1]:g}" for g in geoms], fontsize=8)
        a.set_ylabel(lab)
        a.grid(alpha=0.25, axis="y")
    ax[0].legend(fontsize=8, frameon=False, loc="lower left")
    fig.suptitle("Known-truth fits at 0.2 + 2 C (4 chemistries per cell; bar = mean)", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / "v5_known_truth.png", dpi=150)
    print("written", FIG / "v5_known_truth.png")


if __name__ == "__main__":
    errors_figure()
    kt = ROOT / "results" / "lispan" / "geometry" / "known_truth_v5_0.2+2.json"
    if kt.exists():
        known_truth_figure(kt)
