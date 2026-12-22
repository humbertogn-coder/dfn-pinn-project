"""JES revision, analysis 7: sensitivity of the model-based results of Figures 4 and 5 to the fit flags.

The 54 cells that meet all applicability criteria still carry flags of the fitting tool (a1_rate_cells.csv): a
parameter that is poorly identified, a parameter at the edge of its box, a series resistance at zero, correlated or
non-unique parameters, and others.  Every fit also carries the 'misfit' flag, which fires above 5 mV and is not a
selection criterion.  For each model-based result the analysis is repeated (i) with all cells, (ii) without cells
flagged 'poorly_identified' or 'box_edge', and (iii) without cells that carry any flag other than 'misfit'.

Results covered:
- Figure 4a: rank correlation of the fitted cell resistance with the resistance from the charge branch (the same
  selection as a6_unique_cell_checks.py);
- Figure 4b: signed resistance differences of the electrolyte pairs (a3_z_pairs.csv) and their agreement with the
  charge branch;
- Figure 5b: effect of the electrolyte class on the effective potential of step 1 and on the cell resistance (the mixed
  model of report/spandb/analyze_spandb.py, analysis B, on the described cells).
Figure 5a (sulfur content and midpoint voltage) does not use fitted parameters and is not affected.

Writes paper/jes_revision/results/a7_flag_sensitivity.json.
"""
from __future__ import annotations

import ast
import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from a6_unique_cell_checks import boot_rho, num  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "paper" / "jes_revision" / "results"
SEL = {"all": lambda f: True,
       "without_poorly_identified_or_box_edge": lambda f: not ({"poorly_identified", "box_edge"} & set(f)),
       "without_any_flag_except_misfit": lambda f: not (set(f) - {"misfit"})}
CLASS_ORDER = ["carbonate", "ether (dilute)", "LHCE", "HCE", "fluorinated", "other liquid", "polymer / solid"]


def flags():
    R = pd.read_csv(OUT / "a1_rate_cells.csv")
    return {r.cell: (ast.literal_eval(r.flags) if isinstance(r.flags, str) else []) for r in R.itertuples()}


def fig4a(F):
    rows_t = list(csv.DictReader(open(ROOT / "report/explore/tables/rate_test_branches.csv", encoding="utf-8")))
    best = {}
    for r in rows_t:
        if r["cell"] not in best or num(r["n_currents"]) > num(best[r["cell"]]["n_currents"]):
            best[r["cell"]] = r
    fit = {r["cell"]: r for r in csv.DictReader(open(ROOT / "report/spandb/analysis_v5_rt.csv", encoding="utf-8"))
           if r["room_temperature"] == "True" and r["anode_reference"] == "Li"}
    rows = []
    for r in best.values():
        f = fit.get(r["cell"])
        if not f:
            continue
        z, rc = num(f["Z_cell_ohm_cm2"]), num(r["R_charge_ohm_cm2"])
        if np.isfinite(z) and np.isfinite(rc):
            rows.append({"cell": r["cell"], "paper": r["paper"], "z": z, "rc": rc, "described": f["described"] == "True",
                         "good": f["good"] == "True", "flags": F.get(r["cell"], [])})
    out = {}
    for base, cond in (("all_fitted", lambda x: True), ("calibration_compatible", lambda x: x["good"]),
                       ("all_criteria", lambda x: x["described"])):
        out[base] = {}
        for name, keep in SEL.items():
            d = [x for x in rows if cond(x) and keep(x["flags"])]
            z = np.array([x["z"] for x in d]); rc = np.array([x["rc"] for x in d]); paper = np.array([x["paper"] for x in d])
            s = stats.spearmanr(z, rc)
            out[base][name] = {"cells": len(d), "publications": int(len(set(paper))), "spearman": float(s.statistic),
                               "p": float(s.pvalue), "spearman_ci95_publication_bootstrap": boot_rho(z, rc, paper)}
    return out


def fig4b(F):
    P = pd.read_csv(OUT / "a3_z_pairs.csv")
    out = {}
    for name, keep in SEL.items():
        d = P[[keep(F.get(a, [])) and keep(F.get(b, [])) for a, b in zip(P.a, P.b)]]
        ch = d.dropna(subset=["dR_charge"])
        out[name] = {"pairs": int(len(d)), "publications": int(d.paper.nunique()), "abs_z_above_2": int((d.z.abs() > 2).sum()),
                     "with_charge_slope": int(len(ch)),
                     "same_sign_as_charge_slope": int((np.sign(ch.dZ_b_minus_a) == np.sign(ch.dR_charge)).sum()),
                     "pairs_kept": [f"{a} / {b}" for a, b in zip(d.a, d.b)]}
    return out


def class_effects(F):
    R = pd.read_csv(ROOT / "report/spandb/analysis_v5_rt.csv")
    R = R[(R.room_temperature.astype(str) == "True") & (R.anode_reference == "Li") & (R.described.astype(str) == "True")
          & R["class"].isin(CLASS_ORDER)]
    out = {}
    for y in ("U0_1_mV", "Z_cell_ohm_cm2"):
        out[y] = {}
        for name, keep in SEL.items():
            d = R[[keep(F.get(c, [])) for c in R.cell]].dropna(subset=[y])
            d = pd.DataFrame({"y": d[y].astype(float), "cls": d["class"], "paper": d.paper})
            cls = [c for c in CLASS_ORDER if (d.cls == c).sum() >= 3]
            d = d[d.cls.isin(cls)]
            rec = {"cells": int(len(d)), "publications": int(d.paper.nunique()), "cells_by_class": d.cls.value_counts().to_dict()}
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    m = smf.mixedlm("y ~ C(cls, Treatment('carbonate'))", d, groups=d["paper"]).fit(reml=True)
                ci = m.conf_int()
                rec["effects_vs_carbonate"] = {k.split("T.")[-1].rstrip("]"): [float(m.params[k]), float(ci.loc[k, 0]), float(ci.loc[k, 1]),
                                                                               float(m.pvalues[k])]
                                               for k in m.params.index if k.startswith("C(cls")}
            except Exception as exc:                                                   # noqa: BLE001
                rec["error"] = repr(exc)
            out[y][name] = rec
    return out


def main():
    F = flags()
    D = pd.read_csv(OUT / "a1_rate_cells.csv")
    des = D[D.described]
    cnt = {k: int(sum(k in F[c] for c in des.cell)) for k in sorted({x for c in des.cell for x in F[c]})}
    res = {"cells_meeting_all_criteria": int(len(des)), "flag_counts_in_these_cells": cnt,
           "cells_by_selection": {name: int(sum(keep(F[c]) for c in des.cell)) for name, keep in SEL.items()},
           "note": "'misfit' fires above 5 mV in every fit and is not a selection criterion",
           "fig4a_resistance_vs_charge_branch": fig4a(F), "fig4b_electrolyte_pairs": fig4b(F),
           "fig5b_class_effects": class_effects(F)}
    (OUT / "a7_flag_sensitivity.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8", newline="\n")
    print(json.dumps({k: v for k, v in res.items() if k.startswith(("cells", "flag"))}, indent=1))
    for b, v in res["fig4a_resistance_vs_charge_branch"].items():
        for n, r in v.items():
            print("4a", b, n, r["cells"], round(r["spearman"], 2), [round(x, 2) for x in r["spearman_ci95_publication_bootstrap"]])
    for n, r in res["fig4b_electrolyte_pairs"].items():
        print("4b", n, r["pairs"], r["publications"], r["abs_z_above_2"], r["same_sign_as_charge_slope"], "/", r["with_charge_slope"])
    for y, v in res["fig5b_class_effects"].items():
        for n, r in v.items():
            print("5b", y, n, r["cells"], {k: [round(x, 3) for x in e] for k, e in r.get("effects_vs_carbonate", {}).items()})


if __name__ == "__main__":
    main()
