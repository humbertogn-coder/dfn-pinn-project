#!/usr/bin/env python
"""Registration against the cycle fits of the continuum model on the same pairs of curves (Fig. 7b,c; SI Section S9).

    python paper/jes_revision/analysis/a8_method_comparison.py

For every later cycle that the stored cycle fits of the continuum model mark as described, the later curve is
registered on the reference curve of that fit (the reference of the model fit, not the first cycle from cycle 10).
Each row records the series, the two curve identifiers and the reasons that would exclude it from the main analyses:
the registration is not accepted (no overlap, s at a bound, misfit above 25 mV), the cell is not among the eligible
cells of the rate analysis (a1_rate_cells.csv), or the cycling test is outside the nominal-ambient set.

Two samples are reported: every described later cycle with a registration result (the sample of the stored
comparison) and the restricted sample without any exclusion.  The cycle fits are stored inputs
(results/lispan/cycles/spandb_v5_cycles_all); they are not refitted here.

Outputs: results/a8_method_comparison.json, results/a8_method_comparison.csv
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "report" / "explore"))
import common as C  # noqa: E402
import datasets as D  # noqa: E402

OUT = ROOT / "paper" / "jes_revision" / "results"
MAX_RMS = 25.0


def summary(d):
    if len(d) < 3:
        return {"later_cycles": int(len(d))}
    return {"later_cycles": int(len(d)), "cells": int(d.cell.nunique()), "publications": int(d.paper.nunique()),
            "capacity_scale": {"pearson": float(np.corrcoef(d.s_model, d.s_registration)[0, 1]),
                               "spearman": float(stats.spearmanr(d.s_model, d.s_registration).statistic),
                               "median_abs_difference": float(np.median(abs(d.s_registration - d.s_model))),
                               "mean_difference_registration_minus_model": float(np.mean(d.s_registration - d.s_model))},
            "voltage_shift_mV": {"pearson": float(np.corrcoef(d.dV_model_mV, d.dV_registration_mV)[0, 1]),
                                 "spearman": float(stats.spearmanr(d.dV_model_mV, d.dV_registration_mV).statistic),
                                 "median_abs_difference": float(np.median(abs(d.dV_registration_mV - d.dV_model_mV))),
                                 "mean_difference_registration_minus_model": float(np.mean(d.dV_registration_mV - d.dV_model_mV))},
            "median_misfit_mV": {"registration": float(d.rms_registration_mV.median()), "model": float(d.rms_model_mV.median())}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--spandb", default=None)
    ap.add_argument("--cycles-run", default=str(ROOT / "results" / "lispan" / "cycles" / "spandb_v5_cycles_all"))
    a = ap.parse_args()
    sp = C.spandb_path(a.spandb)
    T = C.tables(sp)
    meta = C.cell_meta(sp, T)
    K = C.curves(sp, T)
    byc = {k["curve"]: k for k in K}
    eligible = set(pd.read_csv(OUT / "a1_rate_cells.csv").cell)
    rows = []
    for f in sorted(Path(a.cycles_run).glob("*.json")):
        if f.name.startswith("summary"):
            continue
        r = json.loads(f.read_text(encoding="utf-8"))
        if r.get("status") != "fitted":
            continue
        for s in r["series"]:
            ref = next((c for c in s["cycles"] if c.get("status") == "reference"), None)
            if not ref or ref["curve_id"] not in byc:
                continue
            kr = byc[ref["curve_id"]]
            for c in s["cycles"]:
                if c.get("status") != "described" or c["curve_id"] not in byc:
                    continue
                kc = byc[c["curve_id"]]
                g = D.register(kr["q"], kr["V"], kc["q"], kc["V"])
                ft = c["fits"]["scaled"]
                outcome = "no_overlap" if g is None else "edge" if g["edge"] else "rms" if g["rms_mV"] > MAX_RMS else "accepted"
                rows.append({"cell": r["cell"], "paper": meta.loc[r["cell"]]["paper"] if r["cell"] in meta.index else r.get("paper"),
                             "test_id": s["test_id"], "i_mA_g": kc["i"], "basis": kc["basis"],
                             "series_id": D.series_id(r["cell"], kc["test"], None if kc["i"] is None else round(kc["i"], 6), kc["basis"]),
                             "reference_cycle": ref["cycle"], "reference_curve_id": ref["curve_id"], "cycle": c["cycle"],
                             "curve_id": c["curve_id"],
                             "s_model": ft["w_rel"], "dV_model_mV": ft["dV_mV"], "rms_model_mV": ft["rms_mV"],
                             "s_registration": np.nan if g is None else g["s"],
                             "dV_registration_mV": np.nan if g is None else g["dV_mV"],
                             "rms_registration_mV": np.nan if g is None else g["rms_mV"],
                             "registration_outcome": outcome,
                             "eligible_rate_cell": r["cell"] in eligible,
                             "cycling_test_nominal_ambient": bool(kc["room_T"])})
    d = pd.DataFrame(rows)
    d["in_restricted_sample"] = (d.registration_outcome == "accepted") & d.eligible_rate_cell & d.cycling_test_nominal_ambient
    assert not d.duplicated(["curve_id", "reference_curve_id"]).any()
    d.to_csv(OUT / "a8_method_comparison.csv", index=False)
    with_result = d[d.registration_outcome != "no_overlap"]
    res = {"definition": "later cycles marked 'described' by the stored cycle fits of the continuum model, registered on the "
                         "reference curve of that fit; s of the model is the capacity scale relative to its reference",
           "sign_conventions": {"s": "capacity scale of the later cycle relative to the reference (1 = unchanged)",
                                "dV": "positive when the later curve is lower than the reference, in mV"},
           "described_later_cycles": int(len(d)),
           "all_with_a_registration_result": summary(with_result),
           "exclusions": {"registration_no_overlap": int((d.registration_outcome == "no_overlap").sum()),
                          "registration_s_at_bound": int((d.registration_outcome == "edge").sum()),
                          "registration_misfit_above_25mV": int((d.registration_outcome == "rms").sum()),
                          "cell_not_eligible_in_rate_analysis": int((~d.eligible_rate_cell).sum()),
                          "cycling_test_outside_nominal_ambient": int((~d.cycling_test_nominal_ambient).sum()),
                          "any": int((~d.in_restricted_sample).sum()),
                          "cells_not_eligible": sorted(d[~d.eligible_rate_cell].cell.unique())},
           "restricted_sample": summary(d[d.in_restricted_sample])}
    (OUT / "a8_method_comparison.json").write_text(json.dumps(res, indent=1), encoding="utf-8", newline="\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
