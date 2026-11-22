"""Per-cycle fit helpers (scripts/lispan_spandb_cycles.py)."""

from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "tests"))

from lispan_spandb_cycles import cycle_fit, cycle_geometry  # noqa: E402


def test_cycle_geometry_modes():
    ref = {"L_cat_um": 60.0, "f": 3.0, "w_geo": 1.2}
    g, wg, notes = cycle_geometry(ref, 0.9, "fixed")
    assert g == {"L_cat_um": 60.0, "f": 3.0} and wg == 1.2 and not notes
    g, wg, notes = cycle_geometry(ref, 0.9, "scaled")            # same L, f follows the active sulfur
    assert g["L_cat_um"] == 60.0 and g["f"] == pytest.approx(3.0 * 0.9 / 1.2) and wg == 0.9 and not notes
    g, wg, notes = cycle_geometry({"L_cat_um": 60.0, "f": 1.1, "w_geo": 1.0}, 0.5, "scaled")
    assert g["f"] == 1.0 and g["L_cat_um"] == pytest.approx(60.0 * 0.55) and "geometry_clipped" in notes
    assert g["f"] * g["L_cat_um"] == pytest.approx(1.1 * 0.5 * 60.0)   # sulfur per area kept when f is clipped


def test_cycle_fit_recovers_network_curve():
    """A curve made by the network at known w_S and d (chemistry and Z fixed) is recovered by cycle_fit in both modes
    when the geometry the curve was made with is the one the fit uses."""
    from test_lispan_geo import _model
    from dfn_pinn.lispan.two_curve import Curve, TwoCurveFit
    m, _ = _model()
    chem = {"dU0_2": 0.01, "dU0_3rel2": -0.01, "b_12": 1.1, "b_3": 1.2, "k0_1": 1.5, "Z_CC": 0.002}
    geo_ref = {"L_cat_um": 60.0, "f": 2.5, "w_geo": 1.0}
    q = np.linspace(20.0, 500.0, 40)
    for mode, w_true in (("fixed", 0.8), ("scaled", 0.8)):
        geo, _, _ = cycle_geometry(geo_ref, w_true, mode)
        gen = TwoCurveFit(m, [Curve(0.4, q, np.zeros_like(q))], geo=geo)
        x = np.array([np.log(w_true), chem["dU0_2"], chem["dU0_3rel2"], np.log(chem["b_12"]), np.log(chem["b_3"]),
                      np.log(chem["k0_1"]), 0.012, chem["Z_CC"]])
        V = gen.model_curves(x)[0]
        r = cycle_fit(m, Curve(0.4, q, V), dict(chem), geo_ref, mode, starts=3)
        assert r["w_S"] == pytest.approx(w_true, rel=2e-3)
        assert r["d_mV"] == pytest.approx(12.0, abs=0.2)
        assert r["rms_mV"] < 0.1


def test_reference_and_changes_rules():
    """Reference = first well-described cycle >= 2; earlier misfits become 'transition', capacity outliers and
    rate-edge cycles keep their status; changes are relative to the reference."""
    from lispan_spandb_cycles import reference_and_changes

    def c(cycle, q_end, w, d, rms, flags=()):
        return {"cycle": cycle, "q_end": q_end, "activation": cycle == 1,
                "fits": {"m": {"w_S": w, "d_mV": d, "k0_1": 2.0, "rms_mV": rms, "flags": list(flags)}}}
    ser = {"current_mA_cm2": 2.0, "cycles": [c(1, 1800, 1.6, -300, 40), c(2, 1400, 1.2, 50, 40), c(10, 600, 1.0, 0, 5),
                                             c(50, 1300, 1.1, -20, 10), c(100, 1200, 1.0, -40, 12),
                                             c(200, 900, 0.8, -60, 15, ["rate_edge"])]}
    reference_and_changes(ser, ["m"], "m")
    st = [x["status"] for x in ser["cycles"]]
    assert st == ["activation", "transition", "outlier", "reference", "described", "rate_edge"]
    assert ser["reference_cycle"] == 50
    f = ser["cycles"][4]["fits"]["m"]
    assert f["w_rel"] == pytest.approx(1.0 / 1.1) and f["dV_mV"] == pytest.approx(20.0) and f["dZ_ohm_cm2"] == pytest.approx(10.0)
