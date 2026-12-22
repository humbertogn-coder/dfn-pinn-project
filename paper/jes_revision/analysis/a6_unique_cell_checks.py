"""JES revision, analysis 6: statistics of the rate tests with both branches, one row per cell, and denominators of the
first-cycle statements.

The stored table report/explore/tables/rate_test_branches.csv has one row per (cell, test, capacity basis); two cells
appear twice, so counts quoted as "cells" in the earlier draft (98 rate tests, 56 cells with a fitted resistance and a
charge-branch slope) counted rate tests.  Here each cell contributes one row (the test with the most currents; the first
on a tie) and the eligible cells are those of the rate analysis (nominal ambient test, lithium reference).
Writes paper/jes_revision/results/a6_unique_cell_checks.json.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "paper" / "jes_revision" / "results"


def num(v):
    try:
        x = float(v)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


def q3(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return [float(v) for v in np.percentile(x, [25, 50, 75])] if len(x) else [float("nan")] * 3


def boot_rho(z, r, paper, n=4000, seed=0):
    rng = np.random.default_rng(seed)
    pubs = np.unique(paper)
    idx = {p: np.nonzero(paper == p)[0] for p in pubs}
    out = []
    for _ in range(n):
        take = np.concatenate([idx[p] for p in rng.choice(pubs, len(pubs))])
        if len(np.unique(z[take])) > 2:
            out.append(stats.spearmanr(z[take], r[take]).statistic)
    return [float(v) for v in np.nanpercentile(out, [2.5, 97.5])]


def main():
    R = list(csv.DictReader(open(ROOT / "report/explore/tables/rate_test_branches.csv", encoding="utf-8")))
    best = {}
    for r in R:
        k = r["cell"]
        if k not in best or num(r["n_currents"]) > num(best[k]["n_currents"]):
            best[k] = r
    U = list(best.values())
    F = {r["cell"]: r for r in csv.DictReader(open(ROOT / "report/spandb/analysis_v5_rt.csv", encoding="utf-8"))
         if r["room_temperature"] == "True" and r["anode_reference"] == "Li"}
    res = {"rows_in_table": len(R), "unique_cells": len(U), "publications": len({r["paper"] for r in U}),
           "cells_listed_twice": sorted({r["cell"] for r in R if sum(x["cell"] == r["cell"] for x in R) > 1}),
           "gap_slowest_current_V_q": q3([num(r["gap_slowest_V"]) for r in U]),
           "cells_with_zero_current_intercept": int(np.isfinite([num(r["gap_zero_current_V"]) for r in U]).sum()),
           "gap_zero_current_V_q": q3([num(r["gap_zero_current_V"]) for r in U]),
           "R_charge_over_R_discharge_median": float(np.nanmedian([num(r["R_charge_ohm_cm2"]) / num(r["R_discharge_ohm_cm2"]) for r in U
                                                               if num(r["R_discharge_ohm_cm2"]) > 0]))}
    rows = []
    for r in U:
        f = F.get(r["cell"])
        if not f:
            continue
        z, rc = num(f["Z_cell_ohm_cm2"]), num(r["R_charge_ohm_cm2"])
        if np.isfinite(z) and np.isfinite(rc):
            rows.append((r["cell"], r["paper"], z, rc, f["described"] == "True", f["good"] == "True"))
    val = {}
    for name, sel in (("all_fitted", rows), ("calibration_compatible", [x for x in rows if x[5]]), ("all_criteria", [x for x in rows if x[4]])):
        z = np.array([x[2] for x in sel]); rc = np.array([x[3] for x in sel]); paper = np.array([x[1] for x in sel])
        s = stats.spearmanr(z, rc)
        val[name] = {"cells": len(sel), "publications": int(len(set(paper))), "spearman": float(s.statistic), "p": float(s.pvalue),
                     "spearman_ci95_publication_bootstrap": boot_rho(z, rc, paper), "Z_over_slope_q": q3(z / rc),
                     "median_Z": float(np.median(z)), "median_slope": float(np.median(rc)), "Z_below_1": int((z < 1).sum())}
    res["fitted_Z_vs_charge_branch_slope"] = val
    # first cycle: denominators of each statement (the stored table has 319 rows; 4 have no later discharge curve)
    FC = list(csv.DictReader(open(ROOT / "report/explore/tables/first_cycle.csv", encoding="utf-8")))
    ratio = np.array([num(r["q1_over_q2"]) for r in FC]); ok = np.isfinite(ratio)
    dv = np.array([num(r["discharge_voltage_gain_mV"]) for r in FC]); cv = np.array([num(r["charge_voltage_gain_mV"]) for r in FC])
    both = np.isfinite(dv) & np.isfinite(cv)
    de = [r for r, o in zip(FC, ok) if o and r["class"] == "ether (dilute)"]
    lino3 = {flag: {"cells": sum(r["lino3"] == flag for r in de), "publications": len({r["paper"] for r in de if r["lino3"] == flag}),
                    "ratio_median": float(np.median([num(r["q1_over_q2"]) for r in de if r["lino3"] == flag]))} for flag in ("True", "False")}
    res["first_cycle"] = {"rows_in_table": len(FC), "cells_with_ratio": int(ok.sum()), "publications_with_ratio": len({r["paper"] for r, o in zip(FC, ok) if o}),
                          "ratio_q": q3(ratio), "relative_drop_from_median_ratio": float(1 - 1 / np.nanmedian(ratio)),
                          "cells_with_both_voltage_changes": int(both.sum()), "discharge_voltage_change_mV_median_both": float(np.median(dv[both])),
                          "charge_voltage_change_mV_median_both": float(np.median(cv[both])),
                          "cells_with_discharge_voltage_change": int(np.isfinite(dv).sum()), "discharge_voltage_change_mV_median_all": float(np.nanmedian(dv)),
                          "dilute_ether_by_LiNO3": lino3}
    (OUT / "a6_unique_cell_checks.json").write_text(json.dumps(res, indent=1), encoding="utf-8", newline="\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
