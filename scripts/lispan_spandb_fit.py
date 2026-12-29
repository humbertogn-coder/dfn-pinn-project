"""Two-curve fits of the cells in SPAN-DB (Li-SPAN-Papers/span_db): every cell with discharge curves at two or more
specific currents is calibrated on its slowest current and the fastest one the network accepts, and the remaining
currents are predicted (docs/TWO_CURVE_TOOL.md).

    python scripts/lispan_spandb_fit.py --spandb <span_db folder> --workers 2 --fv-check
    python scripts/lispan_spandb_fit.py --spandb <span_db> --cells 2019_Chen_088186_C1 --network <checkpoint>

Curve choice per cell:
  - discharge curves with specific capacity (mAh/g) and a known specific current, qc_status ok or flagged (not
    rejected); the rate test (test_type 'rate') when it has two or more currents, else all tests of the cell (flagged
    'mixed_tests');
  - one curve per current, the lowest cycle number but never cycle 1 (SPAN's first discharge is an activation; kept
    only when every curve of the test is numbered 1, i.e. per-step numbering); partial curves (points starting
    beyond 15 % of the end capacity) are dropped;
  - rate order: over the common capacity window the mean voltage must fall with current (25 mV tolerance); the
    curve with most violations (ties: the slowest) is dropped until the order holds;
  - current and capacity on the same mass basis: if the current basis (tests.c_rate_basis) differs from the capacity
    basis (curves.x_basis) it is converted with the S content of the SPAN and the active fraction of the electrode;
    an unreported basis is taken equal to the other one ('basis_assumed' / 'capacity_basis_assumed'), both unreported
    is one unknown basis ('basis_unknown': w_S absorbs it and is not comparable with the S content).  Se- or Te-doped
    SPAN reported per g (S + Se/Te) is fitted on that basis, the current taken on the same basis
    ('chalcogen_basis').
Calibration pair: w_S is estimated from the slowest curve (end capacity / 1200 mAh/g); the slowest and fastest currents
whose estimated model rates sit 1.25x inside the network's range; fallback: the pair whose feasible w_S range is closest
to (or contains) the estimate, widest first.  Predictions are scored inside the network window (T <= 1).
Points: 80, uniform in capacity from 2 % to 90 % of the measured end capacity (the tool's CSV rule).
Output: results/lispan/spandb/<cell>.json, summary.csv and summary.json.

Network v5 (geometry inputs, checkpoint with "geo_inputs"; docs/GEOMETRY.md "SPAN-DB refit with v5"): every cell is
fitted in a model cell with the cell's reported geometry.  The model cell must carry the same current density as the
real one, so its sulfur content is the model-equivalent loading m_eq = w_S x (loading in the data's capacity basis)
[mg model-S/cm2] (one correction iteration when the fitted w_S moves the loading by more than 5 %).  The cathode:
  - thickness reported: L as reported, f = m_eq / (0.767 L / 100 um);
  - porosity reported (no thickness): f from the porosity, L from m_eq;
  - neither: f = 3 (prior, porosity 0.62), L from m_eq; refits at f = 2 and 4 give the geometry spread;
  - no loading: m_eq = 1.22 x 0.95 mg/cm2 (typical utilization x SPAN-DB median loading), refits at x0.5 and x2;
  - f clipped to [1, 5] and L to [20, 200] um (flag geometry_clipped); separator assumed polyolefin (flag otherwise).
The spread (largest change of each parameter over the refits) is added in quadrature to sd_total -> sd_total_geo.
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

import numpy as np  # noqa: E402
import torch  # noqa: E402

from dfn_pinn.lispan.chem_pinn import load_chem_model  # noqa: E402
from dfn_pinn.lispan.two_curve import Curve, TwoCurveFit, fv_check, model_time, network_sd_for, w_bounds, W_LIMITS  # noqa: E402
from lispan_spandb_geometry import num as num_text, separator_class  # noqa: E402

OUT = ROOT / "results" / "lispan" / "spandb"
_W = {}


def num(v):
    try:
        x = float(str(v).strip().split()[0])
        return x if math.isfinite(x) else None
    except (ValueError, IndexError):
        return None


def load_db(root):
    root = Path(root)
    rd = lambda f: list(csv.DictReader(open(root / "db" / f, encoding="utf-8")))       # noqa: E731
    db = {"papers": {r["paper_id"]: r for r in rd("papers.csv")}, "cells": {r["cell_id"]: r for r in rd("cells.csv")},
          "tests": {r["test_id"]: r for r in rd("tests.csv")}, "electrodes": {r["electrode_id"]: r for r in rd("electrodes.csv")},
          "materials": {r["material_id"]: r for r in rd("materials.csv")}, "curves": rd("curves.csv"),
          "scalars": rd("scalars.csv"), "root": root}
    return db


def basis_key(b):
    b = (b or "").strip().lower()
    if b in ("", "nr", "na", "n/a"):
        return "NR"
    if b.startswith("span"):
        return "SPAN"
    if b.startswith("ses2"):
        return "S+Se"
    parts = sorted(x.strip() for x in b.replace(" ", "").split("+"))
    if len(parts) == 2 and "s" in parts and parts[0 if parts[1] == "s" else 1] in ("se", "te"):
        return "S+" + ("Se" if "se" in parts else "Te")    # chalcogen-doped SPAN: capacity per g (S + Se/Te)
    if b == "s" or b.startswith("s ") or b.startswith("s("):
        return "S"
    if b.startswith("electrode"):
        return "electrode" if "tap" not in b else None
    return None


ROOM_T = (15.0, 35.0)    # degC: a test with a stated temperature outside this range is not a room-temperature test


def test_temperature(db, test_id):
    """Temperature of a test [degC] when SPAN-DB states one: the test notes ("-10 C. ...", "60 °C"), else the cell's
    temperature field when it is a single number.  None = not stated (room temperature assumed)."""
    import re
    t = db["tests"].get(test_id, {})
    notes = (t.get("notes") or "").replace("\u2212", "-").replace("\u2013", "-")
    found = [float(m.group(1)) for m in re.finditer(r"(-?\d+(?:\.\d+)?)\s*°\s*C", notes)]
    m = re.match(r"\s*(-\d+|\d{2,3})\s*C\b[.;,]", notes)
    if m:
        found.insert(0, float(m.group(1)))
    found = [v for v in found if -60.0 <= v <= 120.0]          # a synthesis temperature in the notes is not a test temperature
    if found:
        return found[0]
    c = (db["cells"].get(t.get("cell_id"), {}).get("temperature_C") or "").strip().replace("\u2212", "-")
    return float(c) if re.fullmatch(r"-?\d+(?:\.\d+)?", c) else None


def is_room_temperature(T):
    return T is None or ROOM_T[0] <= T <= ROOM_T[1]


def anode_reference(anode):
    """Reference of the cell voltage, from the anode text of SPAN-DB: "Li-In" for a lithium-indium alloy anode, else
    "Li".  A Li-In alloy sits about 0.6 V above Li/Li+, so the whole voltage curve of such a cell is about 0.6 V lower
    than against lithium metal: its potentials cannot be compared with the other cells, and the fit (voltages vs
    Li/Li+, common shift limited to +-200 mV) cannot describe it."""
    import re
    a = (anode or "").replace("\u2013", "-")
    if re.search(r"not\s+li\s*-\s*in\b", a, re.I):
        return "Li"
    return "Li-In" if re.search(r"\bli\s*-\s*in\b|lithium\s*-?\s*indium|\bindium\b", a, re.I) else "Li"


ONE_C_S_MA_G = 1672.0     # mA per g of sulfur at 1 C in the convention of the publications (elemental sulfur)


def current_basis_from_c_rate(i_mA_g, c_rate, s_frac, tol=0.08):
    """Mass basis that a stored specific current is on, read from its value per 1 C: about 1672 mA/g -> 'S', about
    1672 x sulfur fraction -> 'SPAN'; None when the curve has no C-rate or the value fits neither (within `tol` in ln).
    Used only to detect a specific current that is already on the capacity basis although the C-rate of the test is
    defined on another basis (2024_Simanjuntak_144571_C1, 2018_Huang_c8ta03061h_C1-C3 in the snapshot of 2026-11-14)."""
    if not i_mA_g or not c_rate or c_rate <= 0:
        return None
    per_c = i_mA_g / c_rate
    for basis, ref in (("S", ONE_C_S_MA_G), ("SPAN", ONE_C_S_MA_G * s_frac if s_frac else None)):
        if ref and abs(math.log(per_c / ref)) < tol:
            return basis
    return None


def cell_curves(db, cell_id, prefer_room_temperature=True):
    """Chosen discharge curves of a cell: list of dicts (current A/g on the capacity basis, q, V, label, ...) and notes.
    prefer_room_temperature (default since 2026-11-27): among the rate tests of the cell, one at room temperature is
    taken before one that is not.  False = the earlier rule (most currents first), which for He 2022 took the -10 degC
    test although a 22 degC test exists."""
    rows, s_frac, act = curve_rows(db, cell_id)
    temps = {r["test_id"]: test_temperature(db, r["test_id"]) for r in rows}
    return choose_rate_curves(rows, s_frac, act, temps=temps, prefer_room_temperature=prefer_room_temperature)


def curve_rows(db, cell_id):
    """Every usable discharge curve of a cell (all tests): list of dicts with the current [A/g] on the capacity basis,
    raw points, cycle number, test, basis notes; plus the S fraction of the SPAN and the active fraction."""
    cell = db["cells"][cell_id]
    el = db["electrodes"].get(cell["electrode_id"], {})
    mat = db["materials"].get(el.get("material_id", ""), {})
    s_frac = num(mat.get("s_content_wt"))
    s_frac = s_frac / 100.0 if s_frac and s_frac > 1.0 else s_frac
    act = num(el.get("active_wt"))
    act = act / 100.0 if act and act > 1.0 else act
    per_span = {"SPAN": 1.0, "S": s_frac, "electrode": (1.0 / act) if act else None, "unknown": None,
                "S+Se": None, "S+Te": None}   # mass of the basis per g SPAN (S+Se / S+Te: used only on their own basis)
    rows = []
    for k in db["curves"]:
        t = db["tests"].get(k["test_id"])
        if not t or t["cell_id"] != cell_id or k["direction"] != "discharge" or k["qc_status"] == "rejected":
            continue
        if k["x_quantity"] != "specific_capacity":
            continue
        i = num(k["current_specific_mA_g"])
        xb = basis_key(k["x_basis"])
        cb = basis_key(t["c_rate_basis"])
        if i is None or i <= 0 or xb is None or cb is None:
            continue
        notes = []
        if xb.startswith("S+") and cb in ("S", "NR"):
            # doped SPAN: papers that report capacity per g (S + Se/Te) state the current on the same basis (often
            # entered as "S" with the (S + Se) definition in the text)
            cb = xb
            notes.append("chalcogen_current_basis_assumed")
        if xb == "NR" and cb == "NR":
            xb = cb = "unknown"                          # same (unreported) basis assumed: w_S absorbs it, not comparable
            notes.append("basis_unknown")
        elif xb == "NR":
            xb = cb
            notes.append("capacity_basis_assumed")
        elif cb == "NR":
            cb = xb
            notes.append("basis_assumed")
        if xb.startswith("S+"):
            notes.append("chalcogen_basis")          # w_S is per g (S + Se/Te), not comparable with the S content
        if cb != xb and current_basis_from_c_rate(i, num(k["c_rate"]), s_frac) == xb:
            # tests.c_rate_basis is the basis of the C-rate DEFINITION; here the stored specific current is already on
            # the capacity basis (its value per 1 C says so), so it must not be converted a second time
            notes.append(f"current already per {xb}")
        elif cb != xb:
            fa, fb = per_span.get(cb), per_span.get(xb)
            if not fa or not fb:
                continue
            i = i * fa / fb
            notes.append(f"current converted {cb}->{xb}")
        p = db["root"] / (k["points_file"] or f"curves/{k['curve_id']}.csv")
        if not p.exists():
            continue
        d = np.loadtxt(p, delimiter=",", skiprows=1, ndmin=2)
        if d.shape[0] < 10:
            continue
        cyc = num(k["cycle_number"])
        rows.append({"curve_id": k["curve_id"], "test_id": k["test_id"], "test_type": t["test_type"], "i_sp": i / 1000.0,
                     "label": k["legend_label"] or k["rate_reported"], "cycle": cyc, "q_raw": d[:, 0], "v_raw": d[:, 1],
                     "qc": k["qc_status"], "x_basis": xb, "notes": notes, "figure": k["figure"]})
    return rows, s_frac, act


def choose_rate_curves(rows, s_frac, act, temps=None, prefer_room_temperature=True):
    """One curve per current from the rate test (rules in the module docstring)."""
    rate_rows = [r for r in rows if r["test_type"] == "rate"]
    by_test = {}
    for r in rate_rows:
        by_test.setdefault(r["test_id"], []).append(r)
    temps = temps or {}
    pick, mixed = None, False
    order = sorted(by_test.items(), key=lambda kv: -len({round(r["i_sp"], 6) for r in kv[1]}))
    if prefer_room_temperature:      # stable sort: room-temperature tests first, each group still by number of currents
        order = sorted(order, key=lambda kv: not is_room_temperature(temps.get(kv[0])))
    for tid, rs in order:
        if len({round(r["i_sp"], 6) for r in rs}) >= 2:
            pick = rs
            break
    if pick is None:
        pick, mixed = rows, True
    chosen = {}
    for r in pick:
        key = round(r["i_sp"], 6)
        chosen.setdefault(key, []).append(r)
    out, first_dropped, partial = [], [], []
    per_step = all(r["cycle"] == 1 for r in pick)                        # cycle 1 at every step: per-step numbering
    is_full = lambda r: float(np.min(r["q_raw"])) <= PARTIAL_START * float(np.max(r["q_raw"]))   # noqa: E731
    n_full = sum(any(is_full(r) for r in rs) for rs in chosen.values())
    for key, rs in sorted(chosen.items()):
        if n_full >= 2:                                                  # partial curves only when nothing better exists
            rs = [r for r in rs if is_full(r)]
            if not rs:
                partial.append(chosen[key][0]["label"])
                continue
        rs2 = rs if per_step else [r for r in rs if r["cycle"] != 1]     # SPAN's first discharge is an activation cycle
        if not rs2:
            first_dropped.append(rs[0]["label"])
            continue
        rs2.sort(key=lambda r: (r["cycle"] if r["cycle"] is not None else 1e9, r["qc"] != "ok"))
        out.append(rs2[0])
    order_dropped = rate_order_check(out)
    out = [r for r in out if r["label"] not in order_dropped]
    T_test = sorted({temps.get(r["test_id"]) for r in out if temps.get(r["test_id"]) is not None})
    info = {"test_temperature_C": T_test[0] if len(T_test) == 1 else (T_test or None),
            "room_temperature": all(is_room_temperature(t) for t in T_test),
            "s_frac": s_frac, "active_frac": act, "mixed_tests": mixed, "x_bases": sorted({r["x_basis"] for r in out}),
            "first_cycle_dropped": first_dropped, "partial_dropped": partial, "rate_order_dropped": order_dropped,
            "basis_notes": sorted({n for r in out for n in r["notes"]})}
    if len(info["x_bases"]) > 1:
        out = [r for r in out if r["x_basis"] == out[0]["x_basis"]]
    return out, info


PARTIAL_START = 0.15   # a curve whose points start beyond this fraction of its end capacity is partial (hidden start)
RATE_ORDER_TOL = 0.025  # V: a slower discharge may not sit this far below a faster one (mean over the common window)


def rate_order_check(rows):
    """Labels of curves that break the rate order: over the common capacity window (5-70 % of the smallest end
    capacity) the mean voltage must fall with current.  The curve with the most violations is dropped until none
    is left (an activation-like first step of a rate test, a mislabelled or misdigitized line)."""
    if len(rows) < 3:
        return []
    qmax = min(float(np.max(r["q_raw"])) for r in rows)
    qmin = max(float(np.min(r["q_raw"])) for r in rows)
    lo, hi = max(0.05 * qmax, qmin), 0.70 * qmax
    if hi <= lo:
        return []
    grid = np.linspace(lo, hi, 40)
    vbar = {}
    for r in rows:
        o = np.argsort(r["q_raw"])
        vbar[r["label"]] = float(np.mean(np.interp(grid, r["q_raw"][o], r["v_raw"][o])))
    live = sorted(rows, key=lambda r: r["i_sp"])
    dropped = []
    while len(live) >= 3:
        bad = {r["label"]: 0 for r in live}
        for a in range(len(live)):
            for b in range(a + 1, len(live)):
                if vbar[live[a]["label"]] < vbar[live[b]["label"]] - RATE_ORDER_TOL:
                    bad[live[a]["label"]] += 1
                    bad[live[b]["label"]] += 1
        worst = max(bad, key=bad.get)
        if bad[worst] == 0:
            break
        # ties: drop the slowest (the usual culprit is the activation-like first, slowest step of a rate test)
        worst = next(r["label"] for r in live if bad[r["label"]] == bad[worst])
        dropped.append(worst)
        live = [r for r in live if r["label"] != worst]
    return dropped


def to_curve(r, frac=0.90, n=80):
    q, v = r["q_raw"], r["v_raw"]
    order = np.argsort(q)
    q, v = q[order], v[order]
    qq = np.linspace(q.min() + 0.02 * (q.max() - q.min()), frac * q.max(), n)
    return Curve(r["i_sp"], qq, np.interp(qq, q, v), r["label"])


Q_REF = 1200.0          # mAh/g of model sulfur: FV capacity of the nominal chemistry at 0.1-0.3 C (1240 at 0.1 C), the
                        # yardstick for a first w_S estimate
RATE_MARGIN = 1.25      # keep the estimated model rates this factor inside the network's range (leaves w_S free)


def choose_pair(model, curves, q_ends):
    """Calibration pair (indices into curves, sorted by current): estimate w_S from the slowest curve's end capacity
    (q_end / Q_REF), map every current to a model rate, keep those inside [r_min, r_max] with RATE_MARGIN, and take the
    slowest and the fastest of them.  Fallback (fewer than two inside): the widest pair with a non-empty w_S range."""
    w_est = q_ends[0] / Q_REF
    lo, hi = model.rate_min * RATE_MARGIN, model.rate_max / RATE_MARGIN
    inside = [k for k, c in enumerate(curves) if lo <= c.i_sp * model.p.m_S_model * 1e3 / (w_est * 10.0) <= hi]
    if len(inside) >= 2:
        return inside[0], inside[-1], "estimated", w_est
    best = None
    for a in range(len(curves)):
        for b in range(a + 1, len(curves)):
            wl, wh = w_bounds(model.p, [curves[a], curves[b]], model.rate_min, model.rate_max, W_LIMITS)
            if wl > wh * (1 + 1e-9):
                continue
            dist = max(0.0, math.log(wl / w_est), math.log(w_est / wh))   # how far the estimate is from the range
            key = (round(dist, 3), -math.log(curves[b].i_sp / curves[a].i_sp))
            if best is None or key < best[0]:
                best = (key, a, b)
    if best is None:
        return None
    return best[1], best[2], "fallback_closest" if best[0][0] > 0 else "fallback_contains", w_est


def load_network(network):
    """Chemistry network (v2-v4) or geometry network (v5, checkpoint train config with 'geo_inputs')."""
    ck = torch.load(network, map_location="cpu", weights_only=False)
    if "geo_inputs" in ck.get("train", {}):
        from dfn_pinn.lispan.geo_pinn import load_geo_model
        return load_geo_model(network)[0]
    return load_chem_model(network)[0]


def _init(network):
    torch.set_num_threads(1)
    _W["model"] = load_network(network)
    _W["net_sd"] = network_sd_for(network)


# ---------------------------------------------------------------------- geometry (network v5)
M_S_REF = 0.767          # mg S/cm2 of the reference model cell (100 um, f = 1)
F_PRIOR, F_SPREAD = 3.0, (2.0, 4.0)
LOADING_PRIOR, U_TYP, LOAD_SPREAD = 0.95, 1.22, (0.5, 2.0)   # SPAN-DB median loading, median utilization (v4)
L_BOX, F_BOX = (20.0, 200.0), (1.0, 5.0)


def cell_geometry(db, cell_id, x_basis, s_frac, act):
    """Reported geometry of a cell: sulfur loading, loading in the data's capacity basis, thickness, porosity,
    separator class."""
    cell = db["cells"][cell_id]
    el = db["electrodes"].get(cell["electrode_id"], {})
    l_s = num_text(el.get("loading_s_mg_cm2"))
    l_span = num_text(el.get("loading_span_mg_cm2"))
    if l_s is None and l_span is not None and s_frac:
        l_s = l_span * s_frac
    basis_load = None
    if x_basis == "S":
        basis_load = l_s
    elif x_basis == "SPAN":
        basis_load = l_span if l_span is not None else (l_s / s_frac if (l_s is not None and s_frac) else None)
    elif x_basis == "electrode" and l_s is not None and s_frac and act:
        basis_load = l_s / (s_frac * act)
    L = num_text(el.get("thickness_um"))
    por = num_text(el.get("porosity"))
    if por is not None and por > 1.0:
        por /= 100.0
    if por is not None and not 0.05 < por < 0.95:
        por = None
    return {"loading_S_mg_cm2": l_s, "loading_basis_mg_cm2": basis_load, "thickness_um": L, "porosity": por,
            "separator": cell.get("separator"), "separator_class": separator_class(cell.get("separator")),
            "cell_format": cell.get("cell_format")}


def model_geometry(g, w, f_override=None, load_scale=1.0):
    """Model cell {L_cat_um, f} and its provenance for active-sulfur factor w (the current density of the model cell
    equals the real one: model-S loading m_eq = w x loading in the data basis)."""
    from dfn_pinn.lispan.geometry import f_from_porosity
    from dfn_pinn.lispan.params import LiSPANParams
    notes = []
    if g["loading_basis_mg_cm2"] is not None:
        m_eq, src = w * g["loading_basis_mg_cm2"], "w_S x loading (data basis)"
    elif g["loading_S_mg_cm2"] is not None:
        m_eq, src = U_TYP * g["loading_S_mg_cm2"], "typical utilization x loading_S"
        notes.append("loading_basis_assumed")
    else:
        m_eq, src = U_TYP * LOADING_PRIOR, "prior (no loading)"
        notes.append("loading_prior")
    m_eq *= load_scale
    L, f = g["thickness_um"], None
    if f_override is not None:
        f, fsrc = f_override, "spread"
    elif L is not None:
        f, fsrc = m_eq / (M_S_REF * L / 100.0), "thickness"
    elif g["porosity"] is not None:
        f, fsrc = f_from_porosity(LiSPANParams(), g["porosity"]), "porosity"
    else:
        f, fsrc = F_PRIOR, "prior"
        notes.append("f_prior")
    if fsrc != "thickness" or f_override is not None:
        L = 100.0 * m_eq / (M_S_REF * f)
    clipped = False
    if not F_BOX[0] <= f <= F_BOX[1]:
        f = min(max(f, F_BOX[0]), F_BOX[1]); clipped = True
        if fsrc == "thickness":
            L = 100.0 * m_eq / (M_S_REF * f)            # keep the current density: thickness follows the clipped f
    if not L_BOX[0] <= L <= L_BOX[1]:
        L = min(max(L, L_BOX[0]), L_BOX[1]); clipped = True
    if clipped:
        notes.append("geometry_clipped")
    return {"L_cat_um": L, "f": f, "m_eq_mg_cm2": m_eq, "loading_source": src, "f_source": fsrc, "notes": notes}


def fit_geo(model, pair, g, w0, starts, net_sd):
    """v5 fit with the cell's geometry: multi-start at the geometry of w0, one correction when the fitted w_S moves the
    model-equivalent loading by more than 5 %, then the geometry spread (prior f / loading) from the solution."""
    mg = model_geometry(g, w0)
    fit = TwoCurveFit(model, pair, network_sd=net_sd, geo={"L_cat_um": mg["L_cat_um"], "f": mg["f"]})
    sols = fit.fit(starts, 0)
    w1 = math.exp(fit.full(sols[0].x)[0])
    iters = 1
    if abs(math.log(w1 / w0)) > 0.05:
        mg = model_geometry(g, w1)
        fit2 = TwoCurveFit(model, pair, network_sd=net_sd, geo={"L_cat_um": mg["L_cat_um"], "f": mg["f"]})
        if fit2.free == fit.free:
            x0s = [s.x for s in sols[:3]] + [fit2.data_start()]
            sols = sorted((fit2.fit_from(x0) for x0 in x0s), key=lambda s: s.cost)
        else:
            sols = fit2.fit(starts, 0)
        fit, iters = fit2, 2
    rep = fit.report(sols)
    x = np.asarray(rep["x"])
    w = math.exp(x[0])
    alts = []
    if "f_prior" in mg["notes"]:
        alts += [("f", fv, model_geometry(g, w, f_override=fv)) for fv in F_SPREAD]
    if "loading_prior" in mg["notes"] or "loading_basis_assumed" in mg["notes"]:
        alts += [("loading", sc, model_geometry(g, w, load_scale=sc)) for sc in LOAD_SPREAD]
    spread, alt_rows = {}, []
    for kind, val, ag in alts:
        try:
            fa = TwoCurveFit(model, pair, network_sd=net_sd, geo={"L_cat_um": ag["L_cat_um"], "f": ag["f"]})
            sa = fa.fit_from(sols[0].x)
            xa = fa.full(sa.x)
        except ValueError as exc:
            alt_rows.append({"kind": kind, "value": val, "error": str(exc)})
            continue
        pa = fa.natural(xa)
        alt_rows.append({"kind": kind, "value": val, "L_cat_um": ag["L_cat_um"], "f": ag["f"], "params": pa,
                         "rms_mV": 1e3 * float(np.sqrt(np.mean(sa.fun[:fa.n_data] ** 2)))})
        for j, n in enumerate(fit.names):
            dv = xa[j] - x[j]
            dv = 1e3 * dv if (n == "d" or n.startswith("dU0_")) else (1e4 * dv if n == "Z_CC" else 100 * dv)
            spread[n] = max(spread.get(n, 0.0), abs(dv))
    sd_geo = {n: math.sqrt(v ** 2 + spread.get(n, 0.0) ** 2) for n, v in rep["sd_total"].items()}
    geo_info = {**mg, "iterations": iters, "w_S_geometry": w if iters == 2 else w0, "spread": spread,
                "spread_fits": alt_rows, "separator_class": g["separator_class"], "reported": g}
    return fit, sols, rep, geo_info, sd_geo


def run_cell(job):
    cell_id, args = job
    db = _W.setdefault("db", load_db(args["spandb"]))
    model = _W["model"]
    t0 = time.time()
    try:
        rows, info = cell_curves(db, cell_id, prefer_room_temperature=args.get("prefer_room_temperature", True))
        cell = db["cells"][cell_id]
        paper = db["papers"].get(cell_id.rsplit("_C", 1)[0], {})
        base = {"cell": cell_id, "paper": paper.get("paper_id", cell_id.rsplit("_C", 1)[0]), "doi": paper.get("doi"),
                "electrolyte_family": cell["electrolyte_family"], "electrolyte": f"{cell['electrolyte_salts']} in {cell['electrolyte_solvents']}",
                "info_level": cell["info_level"], **info, "n_currents": len(rows)}
        if len(rows) < 2:
            return {**base, "status": "skipped", "reason": "fewer than two usable currents"}
        curves = [to_curve(r, args["frac"], args["n_points"]) for r in rows]
        pair = choose_pair(model, curves, [float(np.max(r["q_raw"])) for r in rows])
        if pair is None:
            return {**base, "status": "skipped", "reason": "no pair inside the network's rate range",
                    "currents_A_g": [c.i_sp for c in curves]}
        a, b, pair_rule, w_est = pair
        base.update(pair_rule=pair_rule, w_est=w_est)
        geo_out = {}
        if hasattr(model, "geo_inputs"):
            g = cell_geometry(db, cell_id, info["x_bases"][0] if info["x_bases"] else "unknown", info["s_frac"],
                              info["active_frac"])
            fit, sols, rep, geo_info, sd_geo = fit_geo(model, [curves[a], curves[b]], g, w_est, args["starts"],
                                                        _W["net_sd"])
            geo_out = {"geo": [math.log(fit.geo["L_cat_um"]), fit.geo["f"]], "geometry": geo_info, "sd_total_geo": sd_geo}
            if g["separator_class"] not in ("celgard_2400", "celgard_2500", "celgard_2325", "celgard_2320",
                                            "celgard_2300", "celgard_other", "pe_20um", "pp_25um", "NR"):
                geo_info["notes"].append("separator_not_polyolefin")
        else:
            fit = TwoCurveFit(model, [curves[a], curves[b]], network_sd=_W["net_sd"])
            sols = fit.fit(args["starts"], 0)
            rep = fit.report(sols)
        x = np.asarray(rep["x"])
        preds = []
        for k, c in enumerate(curves):
            if k in (a, b):
                continue
            try:
                V, T_max = fit.predict(x, c.i_sp, c.q)
                tt = model_time(c.q, c.i_sp, model.ramp_s)
                inside = tt / tt[-1] * T_max <= 1.0                       # T = t / t_end is proportional to t
                if inside.sum() < 5:
                    preds.append({"label": c.label, "i_sp": c.i_sp, "outside_window": float(T_max)})
                    continue
                preds.append({"label": c.label, "i_sp": c.i_sp,
                              "rms_mV": 1e3 * float(np.sqrt(np.mean((V[inside] - c.V[inside]) ** 2))),
                              "rms_all_mV": 1e3 * float(np.sqrt(np.mean((V - c.V) ** 2))), "coverage": float(inside.mean()),
                              "T_max": T_max, "between": curves[a].i_sp < c.i_sp < curves[b].i_sp,
                              "q": c.q.tolist(), "V": V.tolist(), "V_data": c.V.tolist()})
            except ValueError as exc:
                preds.append({"label": c.label, "i_sp": c.i_sp, "outside_range": str(exc)})
        fvc = fv_check(fit, x, refit=False) if args["fv_check"] else None
        Vm = fit.model_curves(x)
        return {**base, "status": "fitted", "calibration": [rows[a]["label"], rows[b]["label"]],
                "calibration_curves": [rows[a]["curve_id"], rows[b]["curve_id"]],
                "calibration_cycles": [rows[a]["cycle"], rows[b]["cycle"]], "curve_notes": sorted({n for r in rows for n in r["notes"]}),
                "currents_A_g": [c.i_sp for c in curves], "labels": [c.label for c in curves],
                "fit": {**{k: rep[k] for k in ("params", "sd", "sd_total", "rms_mV", "rms_per_curve_mV", "T_max", "model_rates",
                                               "U0", "b", "k0_1_mult", "flags", "spread", "x")},
                        **({"sd_total_geo": geo_out["sd_total_geo"], "transport_load_A_m": rep.get("transport_load_A_m")}
                           if geo_out else {})},
                **({k: geo_out[k] for k in ("geo", "geometry")} if geo_out else {}),
                "curves": [{"label": c.label, "i_sp": c.i_sp, "q": c.q.tolist(), "V": c.V.tolist(), "V_fit": v.tolist()}
                           for c, v in zip([curves[a], curves[b]], Vm)],
                "predictions": preds,
                "fv_check": None if fvc is None else {"curves": [{k: v for k, v in r.items() if k != "V"} for r in fvc["curves"]]},
                "wall_s": time.time() - t0}
    except Exception as exc:                                            # noqa: BLE001 - record and go on
        return {"cell": cell_id, "status": "error", "reason": repr(exc), "trace": traceback.format_exc()[-1500:]}


SELECTION_KEYS = ("mixed_tests", "x_bases", "first_cycle_dropped", "partial_dropped", "rate_order_dropped", "basis_notes")


def reuse_result(db, cell_id, folder, prefer_room_temperature=True):
    """Result of an earlier run for this cell when the curves chosen by the current rules are the ones it used
    (same tests, labels and currents); the information fields of the current rules are added.  None = fit again."""
    f = Path(folder) / f"{cell_id}.json"
    if not f.exists():
        return None
    old = json.loads(f.read_text())
    if old.get("status") not in ("fitted", "skipped"):
        return None
    rows, info = cell_curves(db, cell_id, prefer_room_temperature=prefer_room_temperature)
    if any(old.get(k) != info[k] for k in SELECTION_KEYS) or old.get("n_currents") != len(rows):
        return None
    if old["status"] == "fitted":
        ids = {r["curve_id"] for r in rows}
        same = (set(old.get("calibration_curves") or []) <= ids and [r["label"] for r in rows] == old.get("labels")
                and np.allclose([r["i_sp"] for r in rows], old.get("currents_A_g") or [], rtol=1e-9))
        if not same:
            return None
    else:      # skipped: no fit was made; the tests of the chosen curves must not have changed with the temperature rule
        rows_old, _ = cell_curves(db, cell_id, prefer_room_temperature=False)
        if {r["curve_id"] for r in rows} != {r["curve_id"] for r in rows_old}:
            return None
    return {**old, "test_temperature_C": info["test_temperature_C"], "room_temperature": info["room_temperature"]}


def write_summary(out, results, network, n_cells, wall_s):
    """summary.csv / summary.json from the per-cell results (also rebuilt from the per-cell JSONs by --summary-only)."""
    with open(out / "summary.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", "paper", "electrolyte_family", "info_level", "status", "calibration", "rms_mV", "w_S", "sd_w_S_pct",
                    "dU0_2_mV", "dU0_3rel2_mV", "b_12", "b_3", "k0_1", "d_mV", "Z_CC_ohm_cm2", "U0_1", "U0_2", "U0_3",
                    "n_pred", "pred_rms_median_mV", "flags", "s_frac", "x_basis", "L_cat_um", "f", "f_source",
                    "m_eq_mg_cm2", "geo_notes", "test_temperature_C", "room_temperature"])
        for r in sorted(results, key=lambda r: r["cell"]):
            if r["status"] != "fitted":
                w.writerow([r["cell"], r.get("paper"), r.get("electrolyte_family"), r.get("info_level"), r["status"], r.get("reason")])
                continue
            f = r["fit"]; p = f["params"]
            pr = [x["rms_mV"] for x in r["predictions"] if "rms_mV" in x]
            sd_w = f["sd_total"].get("w_S", float("nan"))          # absent when w_S is fixed by the rate range
            w.writerow([r["cell"], r["paper"], r["electrolyte_family"], r["info_level"], "fitted", " + ".join(r["calibration"]),
                        f"{f['rms_mV']:.2f}", f"{p['w_S']:.4f}", f"{sd_w:.2f}", f"{1e3 * p['dU0_2']:.1f}",
                        f"{1e3 * p['dU0_3rel2']:.1f}", f"{p['b_12']:.3f}", f"{p['b_3']:.3f}", f"{p['k0_1']:.3g}",
                        f"{1e3 * p['d']:.1f}", f"{1e4 * p['Z_CC']:.1f}", *[f"{u:.4f}" for u in f["U0"]],
                        len(pr), f"{np.median(pr):.1f}" if pr else "", ";".join(sorted({fl['flag'] for fl in f['flags'] if fl['level'] != 'info'})),
                        r.get("s_frac"), ",".join(r.get("x_bases", [])),
                        *((f"{r['geometry']['L_cat_um']:.1f}", f"{r['geometry']['f']:.3f}", r["geometry"]["f_source"],
                           f"{r['geometry']['m_eq_mg_cm2']:.3f}", ";".join(r["geometry"]["notes"]))
                          if r.get("geometry") else ("", "", "", "", "")),
                        r.get("test_temperature_C", ""), r.get("room_temperature", "")])
    (out / "summary.json").write_text(json.dumps({"network": network, "n_cells": n_cells, "wall_s": wall_s,
                                                  "results": [{k: v for k, v in r.items() if k not in ("curves",)} for r in results]},
                                                 indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spandb", required=True)
    ap.add_argument("--network", default=str(ROOT / "results" / "lispan_chem_runs" / "chem_v2_norar_s0" / "final.pt"))
    ap.add_argument("--cells", nargs="*", default=None)
    ap.add_argument("--frac", type=float, default=0.90)
    ap.add_argument("--n-points", type=int, default=80)
    ap.add_argument("--starts", type=int, default=8)
    ap.add_argument("--fv-check", action="store_true")
    ap.add_argument("--prefer-room-temperature", action=argparse.BooleanOptionalAction, default=True,
                    help="take a room-temperature rate test before one at another stated temperature "
                         "(--no-prefer-room-temperature: the selection of the runs before 2026-11-27)")
    ap.add_argument("--update-from", default=None,
                    help="folder of an earlier run with the same network and options: a cell whose chosen curves did not "
                         "change is copied (with the new information fields) instead of refitted")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--summary-only", action="store_true", help="rebuild summary.csv/json from the per-cell JSONs in --out")
    a = ap.parse_args()
    if a.summary_only:
        out = Path(a.out)
        res = [json.loads(f.read_text()) for f in sorted(out.glob("*.json")) if not f.name.startswith("summary")]
        write_summary(out, res, a.network, len(res), float("nan"))
        print("rebuilt", out / "summary.csv", f"({len(res)} cells)")
        return
    db = load_db(a.spandb)
    if a.cells:
        cells = a.cells
    else:
        cnt = {}
        for k in db["curves"]:
            t = db["tests"].get(k["test_id"])
            if t and k["direction"] == "discharge" and num(k["current_specific_mA_g"]):
                cnt.setdefault(t["cell_id"], set()).add(k["current_specific_mA_g"])
        cells = sorted(c for c, s in cnt.items() if len(s) >= 2)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    args = {"spandb": a.spandb, "frac": a.frac, "n_points": a.n_points, "starts": a.starts, "fv_check": a.fv_check,
            "prefer_room_temperature": a.prefer_room_temperature}
    print(f"{len(cells)} cells, network {a.network}", flush=True)
    results, t0 = [], time.time()
    if a.update_from:
        todo = []
        for c in cells:
            r = reuse_result(db, c, Path(a.update_from), a.prefer_room_temperature)
            if r is None:
                todo.append(c)
                continue
            results.append(r)
            (out / f"{c}.json").write_text(json.dumps(r, indent=1, default=float))
        print(f"{len(results)} cells copied from {a.update_from} (same curves), {len(todo)} to fit: {' '.join(todo)}", flush=True)
        cells_fit = todo
    else:
        cells_fit = cells
    with Pool(a.workers, initializer=_init, initargs=(a.network,)) as pool:
        for r in pool.imap_unordered(run_cell, [(c, args) for c in cells_fit]):
            results.append(r)
            (out / f"{r['cell']}.json").write_text(json.dumps(r, indent=1, default=float))
            if r["status"] == "fitted":
                f = r["fit"]
                pr = [p for p in r["predictions"] if "rms_mV" in p]
                print(f"{r['cell']:34s} {r['electrolyte_family'][:12]:12s} L{r['info_level']:2s} rms {f['rms_mV']:6.1f} mV | "
                      f"w_S {f['params']['w_S']:.3f} d {1e3 * f['params']['d']:+5.0f} Z {1e4 * f['params']['Z_CC']:5.0f} | "
                      f"pred {len(pr)}: " + ", ".join(f"{p['rms_mV']:.0f}" for p in pr) + " mV | "
                      + ",".join(sorted({fl['flag'] for fl in f['flags'] if fl['level'] != 'info'}))
                      + (f" | L {r['geometry']['L_cat_um']:.0f} f {r['geometry']['f']:.2f} ({r['geometry']['f_source']})"
                         if r.get("geometry") else "") + f" ({r['wall_s']:.0f} s)", flush=True)
            else:
                print(f"{r['cell']:34s} {r['status']}: {r.get('reason')}", flush=True)
    write_summary(out, results, a.network, len(cells), time.time() - t0)
    print("written", out, f"({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
