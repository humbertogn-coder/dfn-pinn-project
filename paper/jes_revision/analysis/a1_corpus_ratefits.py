"""JES revision, analysis 1: corpus counts and the funnel of the rate fits (audit items C01, C02, C04, C06, C07).

Reads the SPAN-DB snapshot (env SPANDB) and the stored fit results (results/lispan/spandb_v5_rt/, report/spandb/
analysis_v5_rt.csv).  Nothing is refitted.  Writes paper/jes_revision/results/a1_corpus_ratefits.json.
"""
from __future__ import annotations

import glob
import json
import math
import os
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "report" / "explore"))
sys.path.insert(0, str(ROOT / "report" / "spandb"))
sys.path.insert(0, str(ROOT / "scripts"))
import common as C  # noqa: E402

OUT = ROOT / "paper" / "jes_revision" / "results"
SP = Path(os.environ["SPANDB"])


def wilson(k, n, z=1.96):
    if n == 0:
        return [float("nan")] * 2
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [c - h, c + h]


def corpus():
    db = SP / "db"
    P = pd.read_csv(db / "papers.csv", dtype=str, keep_default_na=False)
    Cc = pd.read_csv(db / "cells.csv", dtype=str, keep_default_na=False)
    M = pd.read_csv(db / "materials.csv", dtype=str, keep_default_na=False)
    E = pd.read_csv(db / "electrodes.csv", dtype=str, keep_default_na=False)
    T = pd.read_csv(db / "tests.csv", dtype=str, keep_default_na=False)
    K = pd.read_csv(db / "curves.csv", dtype=str, keep_default_na=False)
    paper_of = lambda c: re.sub(r"_C\d+.*$", "", c)  # noqa: E731
    with_cells = set(Cc.cell_id.map(paper_of))
    t2c = T.set_index("test_id").cell_id.to_dict()
    with_curves = set(K.test_id.map(t2c).dropna().map(paper_of))
    abc = P[P.relevance.isin(list("ABC"))]
    no_data = sorted(set(abc.paper_id) - with_cells)
    out = {
        "screened": int(len(P)), "relevance_counts": P.relevance.value_counts().to_dict(),
        "paper_type": P.paper_type.value_counts().to_dict(), "status": P.status.value_counts().to_dict(),
        "publications_with_cells": len(with_cells), "publications_with_materials": int(M.paper_id.nunique()),
        "publications_with_curves": len(with_curves),
        "records_marked_extracted_without_data": [
            {"paper_id": p, "doi": P.set_index("paper_id").doi[p], "journal": P.set_index("paper_id").journal[p],
             "reason": P.set_index("paper_id").relevance_reason[p][:160]} for p in no_data],
        "records_without_doi": int((P.doi.str.upper() == "NR").sum()),
        "records_without_doi_with_data": int(((P.doi.str.upper() == "NR") & P.paper_id.isin(with_cells)).sum()),
        "duplicate_doi_among_records_with_doi": int(P[P.doi.str.upper() != "NR"].doi.str.lower().duplicated().sum()),
        "years": [int(P[P.paper_id.isin(with_cells)].year.astype(float).min()), int(P[P.paper_id.isin(with_cells)].year.astype(float).max())],
        "materials": int(len(M)), "electrodes": int(len(E)), "cells": int(len(Cc)), "tests": int(len(T)), "curves": int(len(K)),
        "curves_by_direction": K.direction.value_counts().to_dict(),
        "curves_by_qc": K.qc_status.value_counts().to_dict(),
        "parab_2025_doi_in_corpus": bool(P.doi.str.lower().str.contains("d5ee00618j").any()),
    }
    for col in ("extraction_method", "method", "source_type"):
        if col in K.columns:
            out["curves_by_" + col] = K[col].value_counts().to_dict()
    out["curves_x_quantity"] = K.x_quantity.value_counts().to_dict()
    out["curves_x_basis"] = K.x_basis.map(lambda b: C.basis_key(b) or "other").value_counts().to_dict()
    # reporting of the fields that the analysis needs (cells with at least one curve)
    cells_k = set(K.test_id.map(t2c).dropna())
    cc = Cc[Cc.cell_id.isin(cells_k)]
    el = E.set_index("electrode_id")
    num = C.num
    def has(v):  # noqa: E306
        return num(v) is not None
    out["reporting_cells_with_curves"] = {
        "cells": int(len(cc)),
        "thickness_reported": int(sum(has(el.thickness_um.get(e)) for e in cc.electrode_id)),
        "loading_reported_S_or_SPAN": int(sum(has(el.loading_s_mg_cm2.get(e)) or has(el.loading_span_mg_cm2.get(e)) for e in cc.electrode_id)),
        "cell_temperature_field": int(sum(has(v) for v in cc.temperature_C)),
        "li_thickness": int(sum(has(v) for v in cc.li_thickness_um)), "es_ratio": int(sum(has(v) for v in cc.es_ratio_uL_mg)),
        "separator_reported": int(sum((v or "").strip().upper() not in ("", "NR", "NA") for v in cc.separator)),
    }
    out["curves_with_cycle_number"] = int(sum(has(v) for v in K.cycle_number))
    # temperature rule on the curves with points
    Tb = C.tables(SP)
    KA = C.curves(SP, Tb)
    stated = [k for k in KA if k["T_test"] is not None]
    amb = [k for k in stated if 15 <= k["T_test"] <= 35]
    out["temperature"] = {
        "curves_with_points": len(KA), "stated_temperature": len(stated), "stated_15_to_35": len(amb),
        "stated_outside": len(stated) - len(amb), "not_stated": len(KA) - len(stated),
        "nominal_ambient_or_not_stated": int(sum(k["room_T"] for k in KA)),
        "discharge_charge_nominal": [int(sum(k["room_T"] and k["direction"] == d for k in KA)) for d in ("discharge", "charge")],
        "share_of_selected_curves_with_stated_T": len(amb) / max(1, sum(k["room_T"] for k in KA)),
    }
    meta = C.cell_meta(SP, Tb)
    out["li_in_cells"] = {"all": int((meta.anode_reference != "Li").sum()),
                          "with_curves": int(len(set(meta[meta.anode_reference != "Li"].cell) & {k["cell"] for k in KA}))}
    return out


def rate_fits():
    rows = pd.read_csv(ROOT / "report" / "spandb" / "analysis_v5_rt.csv")
    J = {}
    status = {}
    for f in glob.glob(str(ROOT / "results" / "lispan" / "spandb_v5_rt" / "*.json")):
        d = json.load(open(f, encoding="utf-8"))
        if "cell" not in d:
            continue
        status[d["cell"]] = (d.get("status"), d.get("reason") or d.get("skip_reason") or "")
        if d.get("status") == "fitted":
            J[d["cell"]] = d
    st = pd.Series({k: v[0] + (": " + v[1] if v[1] else "") for k, v in status.items()}).value_counts().to_dict()
    out = {"cells_with_two_or_more_currents": len(status), "status": st, "fitted_all": int(len(rows))}
    not_rt = rows[~rows.room_temperature]
    li_in = rows[rows.anode_reference != "Li"]
    out["excluded_no_ambient_rate_test"] = {"n": int(len(not_rt)), "cells": sorted(not_rt.cell), "temperatures_C": sorted(set(not_rt.test_temperature_C.dropna()))}
    out["excluded_li_in"] = {"n": int(len(li_in)), "cells": sorted(li_in.cell), "overlap_with_temperature": int(len(set(li_in.cell) & set(not_rt.cell)))}
    R = rows[rows.room_temperature & (rows.anode_reference == "Li")].copy()
    out["eligible"] = {"n": int(len(R)), "publications": int(R.paper.nunique())}
    # structure of each rate test
    recs = []
    for c in R.cell:
        d = J[c]
        pr = [p for p in d.get("predictions", []) if "rms_mV" in p]
        btw = [p for p in pr if p.get("between")]
        ext = [p for p in pr if not p.get("between")]
        fv = d.get("fv_check", {}).get("curves", [])
        tl = d["fit"].get("transport_load_A_m") or [np.nan]
        fl = {f["flag"] for f in d["fit"].get("flags", [])}
        recs.append({"cell": c, "n_currents": d.get("n_currents"), "n_between": len(btw), "n_extra": len(ext),
                     "between_max": max([p["rms_mV"] for p in btw], default=np.nan),
                     "between_all": [p["rms_mV"] for p in btw], "extra_all": [p["rms_mV"] for p in ext],
                     "rms": d["fit"]["rms_mV"], "w_S": d["fit"]["params"]["w_S"],
                     "fv_net": max([x.get("rms_net_vs_fv_mV", np.nan) for x in fv], default=np.nan),
                     "fv_data": float(np.sqrt(np.mean([x.get("rms_fv_vs_data_mV", np.nan) ** 2 for x in fv]))) if fv else np.nan,
                     "theta_max": float(np.nanmax(tl)), "flags": sorted(fl), "wall_s": d.get("wall_s"),
                     "thickness_reported": d.get("geometry", {}).get("reported", {}).get("thickness_um") is not None,
                     "loading_reported": d.get("geometry", {}).get("reported", {}).get("loading_S_mg_cm2") is not None,
                     "cal_cycles": d.get("calibration_cycles")})
    S = pd.DataFrame(recs).merge(R[["cell", "paper", "class", "described", "good", "loading_S_mg_cm2", "fv_err_mV"]], on="cell")
    out["structure"] = {
        "exactly_two_usable_currents": int((S.n_currents == 2).sum()),
        "three_or_more_usable_currents": int((S.n_currents >= 3).sum()),
        "with_scored_in_between_prediction": int((S.n_between > 0).sum()),
        "with_only_extrapolated_predictions": int(((S.n_between == 0) & (S.n_extra > 0)).sum()),
        "without_any_scored_prediction": int(((S.n_between == 0) & (S.n_extra == 0)).sum()),
        "in_between_predictions_total": int(S.n_between.sum()), "extrapolated_predictions_total": int(S.n_extra.sum()),
        "cycle_of_rate_curves_stated": int(sum(any(x is not None for x in (c or [])) for c in S.cal_cycles)),
    }

    def funnel(thr, theta_max=None):
        A = S if theta_max is None else S[S.theta_max <= theta_max]
        c1 = A[A.rms <= thr]
        c_fv = c1[~(c1.fv_net > 5.0)]
        c_w = c_fv[c_fv.w_S <= 1.6]
        with_b = c_w[c_w.n_between > 0]
        pass_b = with_b[with_b.between_max <= thr]
        no_b = c_w[c_w.n_between == 0]
        return {"eligible": int(len(A)), "calibration_within": int(len(c1)), "and_solver_check": int(len(c_fv)),
                "and_scale_factor": int(len(c_w)), "interpolation_tested": int(len(with_b)),
                "interpolation_passed": int(len(pass_b)), "calibration_only": int(len(no_b)),
                "all_criteria": int(len(pass_b) + len(no_b)), "publications_all_criteria": int(pd.concat([pass_b, no_b]).paper.nunique())}
    out["funnel_25mV"] = funnel(25.0)
    out["threshold_sensitivity"] = {str(t): funnel(float(t)) for t in (15, 25, 35, 50)}
    out["threshold_sensitivity_theta_le_0.006"] = {str(t): funnel(float(t), 0.006) for t in (15, 25, 35, 50)}
    d54 = S[S.described]
    out["described"] = {
        "n": int(len(d54)), "publications": int(d54.paper.nunique()),
        "interpolation_tested": int((d54.n_between > 0).sum()), "calibration_only": int((d54.n_between == 0).sum()),
        "check_matches_recomputed_all_criteria": int(len(d54)) == out["funnel_25mV"]["all_criteria"],
        "median_solver_vs_network_mV": float(d54.fv_net.median()), "median_solver_vs_data_mV": float(d54.fv_data.median()),
        "theta_above_0.006": int((d54.theta_max > 0.006).sum()),
    }
    # where the 94 - 54 calibration-compatible cells fail
    g = S[S.rms <= 25]
    fail = g[~g.described]
    out["calibration_compatible_not_described"] = {
        "n": int(len(fail)), "in_between_prediction_above_25": int((fail.between_max > 25).sum()),
        "solver_check_above_5": int((fail.fv_net > 5).sum()), "scale_factor_above_1.6": int((fail.w_S > 1.6).sum())}
    out["in_between_predictions"] = {
        "n": int(S.n_between.sum()), "median_mV": float(np.median(np.concatenate([np.array(x) for x in S.between_all if len(x)]))),
        "within_25": int(sum((np.array(x) <= 25).sum() for x in S.between_all)),
        "described_cells_median_mV": float(np.median(np.concatenate([np.array(x) for x in d54.between_all if len(x)]))),
    }
    ex = np.concatenate([np.array(x) for x in S.extra_all if len(x)])
    out["extrapolated_predictions"] = {"n": int(len(ex)), "median_mV": float(np.median(ex)), "within_25": int((ex <= 25).sum())}
    out["misfit_all_median_mV"] = float(S.rms.median())
    out["solver_vs_data_all_median_mV"] = float(S.fv_data.median())
    out["flags"] = pd.Series([f for fl in S["flags"] for f in fl]).value_counts().to_dict()
    out["transport_load"] = {"median": float(S.theta_max.median()), "share_le_0.006": float((S.theta_max <= 0.006).mean()),
                             "p10_p90": [float(S.theta_max.quantile(0.1)), float(S.theta_max.quantile(0.9))],
                             "above_0.03": int((S.theta_max > 0.03).sum()), "above_0.006": int((S.theta_max > 0.006).sum())}
    out["geometry_reporting"] = {"thickness_reported": int(S.thickness_reported.sum()), "loading_reported": int(S.loading_S_mg_cm2.notna().sum()),
                                 "neither": int((~S.thickness_reported & S.loading_S_mg_cm2.isna()).sum())}
    w = S.wall_s.dropna()
    out["fit_wall_time_s"] = {"n": int(len(w)), "median": float(w.median()), "q25": float(w.quantile(.25)), "q75": float(w.quantile(.75)),
                              "note": "one CPU core; includes multistart, geometry refits and the solver check; single precision network"}
    # loading quartiles with intervals; logistic models on the complete cases
    L = S.dropna(subset=["loading_S_mg_cm2"]).copy()
    qs = L.loading_S_mg_cm2.quantile([.25, .5, .75]).tolist()
    L["quart"] = pd.cut(L.loading_S_mg_cm2, [-np.inf] + qs + [np.inf], labels=False)
    out["loading"] = {"n": int(len(L)), "publications": int(L.paper.nunique()), "quartile_edges": qs, "quartiles": []}
    rng = np.random.default_rng(0)
    papers = L.paper.unique()
    boot = {q: [] for q in range(4)}
    for _ in range(4000):
        pp = rng.choice(papers, len(papers))
        B = pd.concat([L[L.paper == p] for p in pp])
        for q in range(4):
            b = B[B.quart == q]
            boot[q].append(b.described.mean() if len(b) else np.nan)
    for q in range(4):
        d = L[L.quart == q]
        out["loading"]["quartiles"].append({"n": int(len(d)), "described": int(d.described.sum()), "share": float(d.described.mean()),
                                            "wilson95": wilson(int(d.described.sum()), len(d)),
                                            "publication_bootstrap95": [float(np.nanpercentile(boot[q], 2.5)), float(np.nanpercentile(boot[q], 97.5))],
                                            "calibration_within_25": int((d.rms <= 25).sum())})
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    L["lnload"] = np.log(L.loading_S_mg_cm2.clip(lower=0.05))
    L["y"] = L.described.astype(int)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m_all = smf.gee("y ~ lnload", "paper", L, family=sm.families.Binomial()).fit()
        Lc = L[L["class"] != "not reported"] if "not reported" in set(L["class"]) else L
        known = [c for c in L["class"].unique() if str(c).lower() not in ("nr", "not reported", "nan")]
        Lc = L[L["class"].isin(known)]
        m_cls = smf.gee("y ~ lnload", "paper", Lc, family=sm.families.Binomial()).fit()
        L["cal"] = (L.rms <= 25).astype(int)
        m_cal = smf.gee("cal ~ lnload", "paper", L, family=sm.families.Binomial()).fit()
    def orr(m, n):  # noqa: E306
        ci = m.conf_int().loc["lnload"]
        return {"n": int(n), "odds_ratio_per_e_fold": float(np.exp(m.params["lnload"])), "ci95": [float(np.exp(ci[0])), float(np.exp(ci[1]))],
                "p": float(m.pvalues["lnload"])}
    out["loading"]["gee_all_complete_cases"] = orr(m_all, len(L))
    out["loading"]["gee_cells_with_known_electrolyte_class"] = orr(m_cls, len(Lc))
    out["loading"]["gee_outcome_calibration_within_25"] = orr(m_cal, len(L))
    out["loading"]["classes_dropped_in_the_original_model"] = sorted(set(L["class"]) - set(Lc["class"]))
    out["class_counts"] = {c: {"fitted": int(len(d)), "publications": int(d.paper.nunique()), "within_25": int((d.rms <= 25).sum()),
                               "described": int(d.described.sum()), "wilson95": wilson(int(d.described.sum()), len(d))}
                           for c, d in S.groupby("class")}
    S.drop(columns=["between_all", "extra_all", "cal_cycles"]).to_csv(OUT / "a1_rate_cells.csv", index=False)
    return out


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"corpus": corpus(), "rate_fits": rate_fits()}
    C.jdump(res, OUT / "a1_corpus_ratefits.json")
    print(json.dumps(res, indent=1, default=str)[:6000])
