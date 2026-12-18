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
