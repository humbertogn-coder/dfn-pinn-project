"""Curve-selection rules of scripts/lispan_spandb_fit.py (no network needed)."""

from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import lispan_spandb_fit as F  # noqa: E402


def _row(label, i, v0, slope=1e-3, q_start=0.0, q_end=600.0, cycle=None):
    q = np.linspace(q_start, q_end, 60)
    return {"label": label, "i_sp": i, "q_raw": q, "v_raw": v0 - slope * q, "cycle": cycle}


def test_basis_key():
    assert F.basis_key("NR") == "NR" and F.basis_key("") == "NR"
    assert F.basis_key("SPAN composite") == "SPAN" and F.basis_key("S") == "S"
    assert F.basis_key("electrode") == "electrode" and F.basis_key("electrode (tap)") is None
    assert F.basis_key("cell") is None
    assert F.basis_key("S+Se") == "S+Se" and F.basis_key("Se+S") == "S+Se" and F.basis_key("S + Te") == "S+Te"
    assert F.basis_key("S+C") is None and F.basis_key("SeS2 (active-material mass)") == "S+Se"


def test_rate_order_drops_an_activation_like_slow_curve():
    rows = [_row("0.1", 0.1, 1.70), _row("0.2", 0.2, 2.10), _row("0.5", 0.5, 2.05), _row("1", 1.0, 1.98)]
    assert F.rate_order_check(rows) == ["0.1"]
    ok = [_row("0.1", 0.1, 2.15), _row("0.2", 0.2, 2.10), _row("0.5", 0.5, 2.05)]
    assert F.rate_order_check(ok) == []
    # a single inversion between two neighbours: the slower one goes (ties)
    tie = [_row("0.1", 0.1, 2.00), _row("0.5", 0.5, 2.10), _row("1", 1.0, 1.90)]
    assert F.rate_order_check(tie) == ["0.1"]
    # within the tolerance nothing is dropped; fewer than three curves are never checked
    near = [_row("0.1", 0.1, 2.08), _row("0.2", 0.2, 2.10), _row("0.5", 0.5, 2.0)]
    assert F.rate_order_check(near) == []
    assert F.rate_order_check(rows[:2]) == []


def test_rate_order_uses_the_common_window():
    # a partial slow curve (only the tail) must not be compared outside the range it covers
    rows = [_row("0.05", 0.05, 2.2, q_start=500.0, q_end=650.0), _row("0.1", 0.1, 2.15), _row("0.5", 0.5, 2.05)]
    assert F.rate_order_check(rows) == []


def _temp(notes, cell_T="NR"):
    db = {"tests": {"t1": {"cell_id": "c1", "notes": notes}}, "cells": {"c1": {"temperature_C": cell_T}}}
    return F.test_temperature(db, "t1")


def test_test_temperature_from_notes_and_cell_field():
    assert _temp("-10 C. Rate capability Fig. 4a") == -10.0
    assert _temp("22 C. Only the profiles are shown") == 22.0
    assert _temp("−20 °C, 3 mg cm−2; Fig. 5c") == -20.0          # Unicode minus
    assert _temp("60 °C C-rate test, cell #4") == 60.0
    assert _temp("profiles at 0.5-10 C, charged at 0.5 C") is None             # C-rates, not degC
    assert _temp("SPAN made at 500 °C; rate test") is None                # synthesis temperature
    assert _temp("rate test", cell_T="60") == 60.0
    assert _temp("rate test", cell_T="room temperature (value NR)") is None
    assert _temp("rate test", cell_T="-10; 22 (separate tests)") is None
    assert F.is_room_temperature(None) and F.is_room_temperature(25.0) and not F.is_room_temperature(-10.0)
    assert not F.is_room_temperature(60.0)


def test_room_temperature_test_is_preferred():
    def rows(test, v0):
        return [dict(_row(lab, i, v0 - 0.1 * i), test_id=test, test_type="rate", curve_id=f"{test}_{lab}", qc="ok", x_basis="S",
                     notes=[]) for lab, i in (("0.2", 0.2), ("0.5", 0.5), ("1", 1.0), ("2", 2.0))]
    cold, warm = rows("T1", 1.9), rows("T2", 2.1)[:3]              # the cold test has more currents
    temps = {"T1": -10.0, "T2": 22.0}
    out, info = F.choose_rate_curves(cold + warm, 0.4, 0.8, temps=temps)
    assert {r["test_id"] for r in out} == {"T2"} and info["room_temperature"] and info["test_temperature_C"] == 22.0
    out, info = F.choose_rate_curves(cold + warm, 0.4, 0.8, temps=temps, prefer_room_temperature=False)
    assert {r["test_id"] for r in out} == {"T1"} and not info["room_temperature"] and info["test_temperature_C"] == -10.0
    # a cell with only a cold test is still fitted, and marked
    out, info = F.choose_rate_curves(cold, 0.4, 0.8, temps=temps)
    assert len(out) == 4 and not info["room_temperature"]


def test_anode_reference():
    assert F.anode_reference("Li metal foil") == "Li"
    assert F.anode_reference("") == "Li" and F.anode_reference(None) == "Li"
    assert F.anode_reference("Li-In alloy (indium foil 100 um + lithium foil 50 um)") == "Li-In"
    assert F.anode_reference("lithium-indium foil") == "Li-In"
    assert F.anode_reference("Li\u2013In alloy") == "Li-In"
    assert F.anode_reference("Li metal (pressed onto SE layer) - NOT Li-In; voltages are vs Li") == "Li"
    assert F.anode_reference("Li in excess, 16 mm") == "Li"          # the word "in" is not indium



def test_current_basis_is_read_from_the_value_per_1C():
    from lispan_spandb_fit import current_basis_from_c_rate
    assert current_basis_from_c_rate(1666.7, 1.0, 0.436) == "S"          # already per g of sulfur
    assert current_basis_from_c_rate(200.0, 0.28, 0.42) == "SPAN"        # per g of composite: 0.28 C x 1672 x 0.42
    assert current_basis_from_c_rate(200.0, None, 0.42) is None          # no C-rate stored
    assert current_basis_from_c_rate(500.0, 1.0, 0.42) is None           # fits neither basis
