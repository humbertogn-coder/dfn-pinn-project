"""Model-free registration of a discharge curve on a reference curve (report/explore/datasets.py)."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "report" / "explore"))

from datasets import at_horizon, mean_voltage, register, slope_per_100  # noqa: E402


def span_like(q_end=1300.0, n=400):
    """A SPAN-like discharge: two sloping regions and a steep tail down to 1.0 V."""
    x = np.linspace(0.01, 1.0, n)
    v = 2.25 - 0.35 * x - 0.25 / (1 + np.exp(-(x - 0.45) / 0.05)) - 0.55 * np.exp((x - 1.0) / 0.10)
    return q_end * x, v


def aged(q, v, s, delta, v_cut=1.0):
    """The same curve with a fraction s of the material left and a uniform voltage loss, cut at v_cut."""
    qa, va = s * q, v - delta
    keep = va >= v_cut
    return qa[keep], va[keep]


def test_register_recovers_stretch_and_shift():
    q, v = span_like()
    for s, d in ((0.9, 0.02), (0.75, 0.08), (0.6, 0.15), (1.05, -0.03)):
        qa, va = aged(q, v, s, d)
        g = register(q, v, qa, va)
        assert abs(g["s"] - s) < 0.004, (s, g)
        assert abs(g["dV_mV"] - 1e3 * d) < 2.0, (d, g)
        assert g["rms_mV"] < 2.0
        # the two numbers close the capacity balance: q_rel = s * x_delta
        assert abs(qa[-1] / q[-1] - g["s"] * g["x_delta"]) < 0.01


def test_register_separates_voltage_loss_from_material_loss():
    q, v = span_like()
    qa, va = aged(q, v, 1.0, 0.20)            # no material lost: the capacity falls only because the cut-off comes early
    g = register(q, v, qa, va)
    assert qa[-1] / q[-1] < 0.99
    assert abs(g["s"] - 1.0) < 0.004
    assert abs(g["dV_mV"] - 200.0) < 2.0


def test_register_with_noise_and_few_points():
    rng = np.random.default_rng(0)
    q, v = span_like(n=60)
    qa, va = aged(q, v, 0.8, 0.05)
    g = register(q, v + rng.normal(0, 0.004, len(v)), qa, va + rng.normal(0, 0.004, len(va)))
    assert abs(g["s"] - 0.8) < 0.02
    assert abs(g["dV_mV"] - 50.0) < 8.0


def test_helpers():
    q, v = span_like()
    assert 1.6 < mean_voltage(q, v) < 2.2
    assert np.isnan(mean_voltage(q[200:], v[200:]))          # curve without its start
    assert abs(slope_per_100([10, 60, 110], [1.0, 0.95, 0.90]) + 0.10) < 1e-9
    assert np.isnan(slope_per_100([10, 20], [1.0, 0.9]))     # span below the minimum
    assert abs(at_horizon([10, 110], [1.0, 0.8], 10, 50) - 0.9) < 1e-9
    assert np.isnan(at_horizon([10, 40], [1.0, 0.9], 10, 50))


# ------------------------------------------------------------------ series key of registered_series
def _meta(cells):
    import pandas as pd
    cols = ("year", "salt", "separator", "dopant", "s_frac", "loading_S_mg_cm2", "li_thickness_um", "es_ratio",
            "temperature_C", "format", "synthesis_T_C", "li_metal", "electrode", "material")
    rows = [{"cell": c, "paper": "P1", "class": "carbonate", **{k: None for k in cols}} for c in cells]
    return pd.DataFrame(rows).set_index("cell")


def _curve(cell, test, i, basis, cycle, s=1.0, delta=0.0):
    q, v = span_like()
    qa, va = aged(q, v, s, delta)
    return {"type": "cycling", "direction": "discharge", "cell": cell, "test": test, "i": i, "basis": basis,
            "cycle": cycle, "qc": "ok", "q": qa, "V": va, "g_s_per_g_basis": 1.0}


def test_series_key_keeps_two_mass_bases_apart():
    from datasets import registered_series
    K = [_curve("C1", "T1", 100.0, b, c, s) for b in ("S", "SPAN") for c, s in ((10, 1.0), (40, 0.95), (80, 0.9))]
    G, GL = registered_series(K, _meta(["C1"]), ref_min_cycle=10)
    assert len(G) == 2 and G.series_id.nunique() == 2
    assert sorted(G.series) == ["T1@100.0#S", "T1@100.0#SPAN"]          # basis appended only when needed
    assert not GL.duplicated(["series_id", "cycle"]).any()
    assert set(GL.basis) == {"S", "SPAN"}


def test_series_label_without_basis_and_without_current():
    from datasets import registered_series, series_labels
    assert series_labels([("C1", "T1", 100.0, "S")]) == {("C1", "T1", 100.0, "S"): "T1@100.0"}
    K = [_curve("C2", "T2", None, "S", c, s) for c, s in ((10, 1.0), (60, 0.9))]
    G, GL = registered_series(K, _meta(["C2"]), ref_min_cycle=10)
    assert list(G.series) == ["T2@None"] and G.series_id.iloc[0] == "C2|T2|None|S"
    assert G.i_mA_g.isna().all() and GL.i_mA_g.isna().all()


def test_register_without_crossing_gives_x_equal_one():
    q, v = span_like()
    keep = v >= 1.6                                   # reference recorded only down to 1.6 V
    qa, va = aged(q, v, 0.9, 0.0, v_cut=1.0)          # later curve continues to 1.0 V
    g = register(q[keep], v[keep], qa, va)
    assert g is not None and g["x_delta"] == 1.0      # no extrapolation beyond the reference curve


def test_register_truncated_discharge_goes_to_the_cut_off_term():
    q, v = span_like()
    n = int(0.8 * len(q))
    g = register(q, v, q[:n], v[:n])                  # same profile stopped at 80 % of the capacity
    assert abs(g["s"] - 1.0) < 0.004 and abs(g["dV_mV"]) < 2.0
    assert abs(g["x_delta"] - q[n - 1] / q[-1]) < 0.01  # the loss is in s(1 - x), not in 1 - s


def test_rejected_cycles_are_counted_by_reason_in_the_same_pass():
    from datasets import registered_series
    K = [_curve("C3", "T1", 500.0, "S", c, s=s) for c, s in ((10, 1.0), (30, 0.95), (60, 0.90))]
    # a later cycle that cannot be superposed on the reference: misfit above the threshold
    bad = _curve("C3", "T1", 500.0, "S", 90, s=0.9)
    bad["V"] = bad["V"] + 0.12 * np.sin(np.linspace(0.0, 25.0, len(bad["V"])))
    K.append(bad)
    attempts = []
    G, GL = registered_series(K, _meta(["C3"]), ref_min_cycle=10, attempts=attempts)
    g = G.iloc[0]
    assert g.n_bad == g.n_no_overlap + g.n_edge + g.n_rms
    assert len(attempts) == 3                                   # one record per later cycle
    assert sum(a["outcome"] == "accepted" for a in attempts) == (GL.dn > 0).sum()
    assert sum(a["outcome"] != "accepted" for a in attempts) == g.n_bad == 1
    assert {a["outcome"] for a in attempts} <= {"accepted", "no_overlap", "edge", "rms"}
