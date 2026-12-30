#!/usr/bin/env python
"""Tables of the Supporting Information, written from the result files.

    python paper/jes_revision/make_si_tables.py

Outputs
    si_tables/S<number>_<name>.md   the tables as they appear in the Supporting Information (markdown)
    companion/*.csv                 companion files of Tables S13, S22, S25, S28, S29 and S30 and of Figure S3:
                                    full rows, identifiers of the publications and cells, unrounded values

Tables S2, S3 and S5 describe the model and are written in the Supporting Information itself; Tables S31 to S35 hold
the checks added in the revision (analysis/a9_review_checks.py, a10_fixed_cathode_control.py); Table S11 is a stored
result of the simulated cycling test and Table S19 is read from report/spandb/analysis_v5_rt.json (see RESULTS_MAP.md).
No analysis is done here apart from formatting and the simple counts noted in the code.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = HERE / "results"
OUT = HERE / "si_tables"
OUT.mkdir(parents=True, exist_ok=True)
COMP = HERE / "companion"
COMP.mkdir(exist_ok=True)
NUMBER = {"corpus": 1, "mesh": 4, "runs": 6, "flags": 7, "rate_funnel": 8, "thresholds": 9, "known_truth": 10, "stress": 12, "reg_funnel": 13,
          "balance": 14, "identifiability": 15, "sensitivity": 16, "classes_fit": 17, "loading": 18, "flag_sensitivity": 20, "z_charge": 21,
          "z_pairs": 22, "sulfur": 23, "labels": 24, "contrasts": 25, "by_span": 26, "classes_fade": 27, "pairs_modified": 28, "screen": 29,
          "first_cycle": 30, "deviations": 31, "capacity_error": 32, "baseline": 33, "rate_share": 34, "modifier_length": 35}


def companion(name, header, body):
    with open(COMP / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(body)
    print("companion", name, len(body), "rows")


def jl(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def rows(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def num(v):
    try:
        x = float(v)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


def pf(p):
    if p != p:
        return ""
    return "< 0.001" if p < 0.001 else (f"{p:.4f}" if p < 0.01 else (f"{p:.3f}" if p < 0.1 else f"{p:.2f}"))


def peq(p):
    t = pf(p)
    return ("p " + t) if t.startswith("<") else ("p = " + t)


def sgn(x, d=0):
    return f"{x:+.{d}f}".replace("-", "−")


# page and font of the Word version: Letter page with 1-inch margins, 0.05-inch cell margins (make_docx.py) and 8-pt
# table text, about 0.056 inch per character
TEXT_WIDTH_IN, CELL_PAD_IN, CHAR_IN = 6.5, 0.10, 0.056


def _words(text):
    # pieces of text that a line break does not split: words, and the parts of a word after "/", "-" or "–"
    return [t for t in re.split(r"\s+|(?<=[/\-–])", str(text)) if t]


def column_widths(header, body, cap=30):
    """Relative column widths, written as the number of dashes under the header (pandoc reads them when a table is
    converted to Word). Each column is at least as wide as its longest word, header included (at most 12 characters),
    so that no word is split across lines; the rest of the page width goes to the columns with longer text, up to
    `cap` characters each."""
    n = len(header)
    avail = (TEXT_WIDTH_IN - n * CELL_PAD_IN) / CHAR_IN
    low, natural = [], []
    for j, h in enumerate(header):
        cells = [str(r[j]) for r in body]
        words = _words(h) + [w for c in cells for w in _words(c)]
        low.append(max(3, min(12, max((len(w) for w in words), default=3))))
        natural.append(max(low[-1], min(cap, max((len(c) for c in cells), default=0))))
    if sum(natural) <= avail:
        w = natural
    elif sum(low) >= avail:
        w = low
    else:
        k = (avail - sum(low)) / sum(b - a for a, b in zip(low, natural))
        w = [a + (b - a) * k for a, b in zip(low, natural)]
    pad = CELL_PAD_IN / CHAR_IN + 1          # cell margins plus one character for wide glyphs (−, Δ, Ω)
    return [max(3, round(x + pad)) for x in w]


def table(name, header, body, note="", cap=30):
    width = column_widths(header, body, cap)
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join("-" * w for w in width) + " |"]
    lines += ["| " + " | ".join(str(c) for c in r) + " |" for r in body]
    assert not any("|" in str(c) for r in [header, *body] for c in r), f"{name}: a cell contains the column separator"
    (OUT / f"S{NUMBER[name]:02d}_{name}.md").write_text(f"**Table S{NUMBER[name]}.**\n\n" + "\n".join(lines) + ("\n\n" + note if note else "") + "\n", encoding="utf-8", newline="\n")
    print(name, len(body), "rows")


A1, A2, A3, A4, A5, A6 = (jl(RES / f) for f in ("a1_corpus_ratefits.json", "a2_registration.json", "a3_statistics.json", "a4_fv_tests.json",
                                              "a5_locked_test_set.json", "a6_unique_cell_checks.json"))
A9 = jl(RES / "a9_review_checks.json") if (RES / "a9_review_checks.json").exists() else None
A10 = jl(RES / "a10_fixed_cathode_control.json") if (RES / "a10_fixed_cathode_control.json").exists() else None
FIGS = jl(HERE / "figures" / "figures.json")
# Identifiers of the publications (DOI, year, first author, journal).  With the database snapshot (SPANDB) the list is
# written to companion/publications.csv for the publications with extracted data; without it the stored list is read.
# companion/doi_corrections.csv completes DOIs that are cut short in the snapshot; a correction applies only while the
# snapshot still holds the value named in its column doi_in_database.
PAPERS = {}
sp = __import__("os").environ.get("SPANDB")
if sp:
    with_data = {r["paper_id"] for r in rows(Path(sp) / "db" / "materials.csv")}
    PAPERS = {r["paper_id"]: r for r in rows(Path(sp) / "db" / "papers.csv") if r["paper_id"] in with_data}
    if (COMP / "doi_corrections.csv").exists():
        for r in rows(COMP / "doi_corrections.csv"):
            if PAPERS.get(r["publication_id"], {}).get("doi") == r["doi_in_database"]:
                PAPERS[r["publication_id"]]["doi"] = r["doi"]
    companion("publications", ["publication_id", "doi", "year", "first_author", "journal"],
              [(k, r["doi"], r["year"], r["first_author"], r["journal"]) for k, r in sorted(PAPERS.items())])
elif (COMP / "publications.csv").exists():
    PAPERS = {r["publication_id"]: r for r in rows(COMP / "publications.csv")}


def corpus():
    c, t = A1["corpus"], A1["corpus"]["temperature"]
    rc = c["relevance_counts"]
    em = c["curves_by_extraction_method"]
    rep = c["reporting_cells_with_curves"]
    body = [
        ("Publication records screened", f"{c['screened']}"),
        ("Voltage–capacity curves of one electrode at two or more currents / at one current / scalar values only", f"{rc['A']} / {rc['B']} / {rc['C']}"),
        ("Reviews or out of scope", f"{rc['D']}"),
        ("Records marked for extraction; of these, a review without original data", f"{c['status']['extracted']}; 1"),
        ("Publications with extracted data; with digitized curves", f"{c['publications_with_cells']}; {c['publications_with_curves']}"),
        ("Records without a DOI (with data)", f"{c['records_without_doi']} ({c['records_without_doi_with_data']})"),
        ("Publication years", f"{c['years'][0]}–{c['years'][1]}"),
        ("Materials; electrodes; cells; tests", f"{c['materials']:,}; {c['electrodes']:,}; {c['cells']:,}; {c['tests']:,}"),
        ("Digitized curves (discharge / charge)", f"{c['curves']:,} ({c['curves_by_direction']['discharge']:,} / {c['curves_by_direction']['charge']:,})"),
        ("Extraction from numerical data of the authors / vector paths / rendered image", f"{em['source_data']} / {em['vector'] + em['vector_markers']} / {em['raster']:,}"),
        ("Curves that passed all automated checks / flagged", f"{c['curves_by_qc']['ok']:,} / {c['curves_by_qc']['flagged']:,}"),
        ("Curves with a stated cycle number", f"{c['curves_with_cycle_number']:,}"),
        ("Capacity basis of the curves: SPAN / sulfur / not reported / electrode / S+Se / S+Te / other", " / ".join(f"{c['curves_x_basis'][k]:,}" for k in ("SPAN", "S", "NR", "electrode", "S+Se", "S+Te", "other"))),
        ("Voltage against specific capacity, ten points or more", f"{t['curves_with_points']:,}"),
        ("Of these, with a stated test temperature (15–35 °C / outside)", f"{t['stated_temperature']:,} ({t['stated_15_to_35']:,} / {t['stated_outside']})"),
        ("Of these, without a stated temperature", f"{t['not_stated']:,}"),
        ("Nominal ambient or temperature not reported (discharge / charge)", f"{t['nominal_ambient_or_not_stated']:,} ({t['discharge_charge_nominal'][0]:,} / {t['discharge_charge_nominal'][1]:,})"),
        ("Cells with curves; with reported thickness / loading / temperature field / separator", f"{rep['cells']}; {rep['thickness_reported']} / {rep['loading_reported_S_or_SPAN']} / {rep['cell_temperature_field']} / {rep['separator_reported']}"),
        ("Cells with a lithium–indium anode (with curves)", f"{c['li_in_cells']['all']} ({c['li_in_cells']['with_curves']})"),
    ]
    table("corpus", ["Item", "Count"], body)


def runs():
    design = jl(REPO / "configs/lispan_geo_design_v5.json")
    names = {"geo_v5_warm_s0": "Warm start, seed 0 (used)", "geo_v5_warm_s1": "Warm start, seed 1", "geo_v5_s0": "Random start, seed 0", "geo_v5_s1": "Random start, seed 1"}
    body = []
    if not all((REPO / f"results/lispan_geo_runs/{run}/best_metrics.json").exists() for run in names):
        print("runs: Table S6 kept as stored (its first two columns need the run metrics of LiSPAN_weights.zip)")
        return
    for run, lab in names.items():
        m = jl(REPO / f"results/lispan_geo_runs/{run}/best_metrics.json")
        sel = [m[f"V_rmse_out_mV@{c['id']}"] for c in design["eval_cases"] if c["select"]]
        val = [m[f"V_rmse_out_mV@{c['id']}"] for c in design["eval_cases"] if not c["select"]]
        cl = max(abs(m[f"cliff_shift_pct@{c['id']}"]) for c in design["eval_cases"])
        r = A5["runs"][run]
        body.append((lab, f"{np.mean(sel):.2f}", f"{np.mean(val):.2f} ({np.max(val):.1f})", f"{r['mean_mV']:.2f} ({r['median_mV']:.2f}; {r['max_mV']:.1f})",
                     f"{100 * r['share_below_2mV']:.0f}% / {100 * r['share_below_5mV']:.0f}%", f"{r['mean_theta_le_0.006']:.2f} / {r['mean_theta_gt_0.006']:.1f}", f"{cl:.2f}% / {r['end_shift_max_pct']:.2f}%"))
    table("runs", ["Run", "Checkpoint selection (24), mean", "Validation (72), mean (max)", "Locked test (60), mean (median; max)", "Locked cases below 2 mV / 5 mV",
                   "Locked mean, Θ ≤ 0.006 (52) / > 0.006 (8)", "Largest shift of the end of discharge, reference cases / locked"], body,
          "Voltage errors are r.m.s. differences in mV over the first 95% of the discharge, after the first 100 s and outside a band of ±1% of the duration around a steep "
          "voltage drop of the reference. The last column gives the relative shift of the end of the discharge. "
          + (lambda a: f"With every point after the first 100 s the mean error of the selected run is {a['mean_mV']:.2f} mV (median {a['median_mV']:.2f}, maximum {a['max_mV']:.1f}), "
             f"{a['cases_above_5mV']} cases exceed 5 mV, and the means are {a['mean_theta_le_0.006']:.2f} mV at Θ ≤ 0.006 A m⁻¹ and {a['mean_theta_gt_0.006']:.1f} mV above.")(A5["runs"]["geo_v5_warm_s0"]["all_points"]))


def known():
    k = FIGS["fig3"]["known_truth_rms"]
    if not (REPO / "results/lispan/geometry/known_truth_v5_0.2+2.json").exists():
        print("known: Table S10 kept as stored (its last two columns need LiSPAN_simulated_tests.zip)")
        return
    d = jl(REPO / "results/lispan/geometry/known_truth_v5_0.2+2.json")
    mis, pred = {}, {}
    for r in d["results"]:
        for vn, ft in r["fits"].items():
            if ft.get("same_as"):
                ft = r["fits"][ft["same_as"]]
            if "err" in ft:
                mis.setdefault(vn, []).append(ft["rms_mV"])
                pred.setdefault(vn, []).extend(v["rms_mV"] for v in ft["predictions"].values() if "rms_mV" in v)
    extra = ""
    if A9 and "loading_only" in A9.get("recovery_test", {}):
        r4, lo = A9["recovery_test"]["fixed_geometry_surrogate_without_thinnest_cathode"], A9["recovery_test"]["loading_only"]
        extra = (f" Without the four cells with the {r4['cathode_left_out_um']:.0f} µm cathode, the errors of the fixed-geometry surrogate are {r4['rms_U1_mV']:.1f}, {r4['rms_U2_mV']:.1f} and "
                 f"{r4['rms_U3_mV']:.1f} mV ({r4['cells']} cells). In {lo['cells_where_the_assumed_f_is_true']} of the 20 cells the assumed f = 3 is the true value, so the loading-only fit "
                 f"equals the fit with the true geometry; in the other {lo['other_cells']} cells the r.m.s. error of Z is {100 * lo['rms_Z_over_true_Z_in_the_other_cells']:.0f}% of the true resistance.")
    body = []
    for vn, lab in (("v5_true", "Geometry-dependent, true thickness and porosity"), ("v5_load", "Geometry-dependent, sulfur loading only (f = 3 assumed)"), ("v4", "Fixed geometry")):
        e = k[vn]
        body.append((lab, f"{e['U1']:.1f}", f"{e['U2']:.1f}", f"{e['U3']:.1f}", f"{e['b12']:.1f}", f"{e['b3']:.1f}", f"{e['k1']:.1f}", f"{e['u']:.2f}", f"{e['Z']:.1f}",
                     f"{min(mis[vn]):.1f}–{max(mis[vn]):.1f}", f"≤ {max(pred[vn]):.1f}"))
    if A10 and "Z_ohm_cm2" in A10["rms_fixed_cathode"]:
        c = A10["rms_fixed_cathode"]
        body.insert(2, ("Geometry-dependent, cathode fixed at 100 µm and f = 1 (control)", f"{c['U1']:.1f}", f"{c['U2']:.1f}", f"{c['U3']:.1f}", f"{c['b12_pct']:.1f}", f"{c['b3_pct']:.1f}",
                        f"{c['k1_pct']:.1f}", f"{c['u_pct']:.2f}", f"{c['Z_ohm_cm2']:.1f}", f"{c['smallest_misfit_mV']:.1f}–{c['largest_misfit_mV']:.1f}", f"≤ {c['largest_interpolated_prediction_mV']:.1f}"))
        body[3] = ("Fixed-geometry surrogate (100 µm, f = 1; 618 µm glass-fibre separator)",) + body[3][1:]
    table("known_truth", ["Surrogate and geometry given to the fit", "U₁ (mV)", "U₂ (mV)", "U₃ (mV)", "b₁₂ (%)", "b₃ (%)", "k₁ (%)", "u (%)", "Z (Ω cm²)", "Misfit (mV)", "Interpolated predictions (mV)"], body,
          "R.m.s. error of each recovered parameter over the 20 simulated cells, all with the 25 µm polyolefin separator. For the fits with a fixed cathode, Z is converted to "
          "the area of the simulated cell. The fixed-geometry surrogate differs from the simulated cells in the separator as well as in the cathode; the control row changes the cathode only." + extra)


NOPAIR = "skipped: no pair inside the network's rate range"


def funnel():
    f, rf = A1["rate_fits"]["funnel_25mV"], A1["rate_fits"]
    st = rf["structure"]
    body = [("Cells with discharge curves at two or more currents", rf["cells_with_two_or_more_currents"]),
            ("Not fitted: fewer than two usable currents / no pair inside the rate range", f"{rf['status']['skipped: fewer than two usable currents']} / {rf['status'][NOPAIR]}"),
            ("Fitted", rf["fitted_all"]),
            ("Excluded: no rate test at nominal ambient or unreported temperature (−20, 60 or 70 °C)", rf["excluded_no_ambient_rate_test"]["n"]),
            ("Excluded: lithium–indium anode", rf["excluded_li_in"]["n"]),
            ("Eligible cells (publications)", f"{f['eligible']} ({rf['eligible']['publications']})"),
            ("Eligible cells with exactly two usable currents / three or more", f"{st['exactly_two_usable_currents']} / {st['three_or_more_usable_currents']}"),
            ("Eligible cells with a scored interpolated prediction / only extrapolated / none", f"{st['with_scored_in_between_prediction']} / {st['with_only_extrapolated_predictions']} / {st['without_any_scored_prediction']}"),
            ("Calibration-compatible: misfit of the two fitted curves ≤ 25 mV", f['calibration_within']),
            ("and solver within 5 mV of the surrogate", f['and_solver_check']),
            ("and scale factor u ≤ 1.6", f['and_scale_factor']),
            ("of these, with an interpolated prediction; passed (all within 25 mV)", f"{f['interpolation_tested']}; {f['interpolation_passed']}"),
            ("of these, without an interpolated prediction (calibration only)", f['calibration_only']),
            ("All applicability criteria (publications)", f"{f['all_criteria']} ({f['publications_all_criteria']})")]
    n = rf["calibration_compatible_not_described"]
    table("rate_funnel", ["Step", "Cells"], body,
          f"Of the {n['n']} calibration-compatible cells that do not meet all criteria, {n['in_between_prediction_above_25']} fail an interpolated prediction, {n['solver_check_above_5']} the solver check and {n['scale_factor_above_1.6']} the bound on u (a cell can fail more than one).")
    ts, tl = rf["threshold_sensitivity"], rf["threshold_sensitivity_theta_le_0.006"]
    body = []
    for t in ("15", "25", "35", "50"):
        a, b = ts[t], tl[t]
        body.append((f"{t} mV", a["calibration_within"], f"{a['interpolation_tested']}; {a['interpolation_passed']}", a["calibration_only"], f"{a['all_criteria']} ({a['publications_all_criteria']})",
                     b["calibration_within"], f"{b['all_criteria']}"))
    table("thresholds", ["Threshold", "Calibration-compatible", "Interpolation tested; passed", "Calibration only", "All criteria (publications)",
                         f"Θ ≤ 0.006 A m⁻¹ ({tl['25']['eligible']} cells): calibration-compatible", "Θ ≤ 0.006 A m⁻¹: all criteria"], body)
    fl = rf["flags"]
    lab = {"misfit": "Misfit above 5 mV, the level of the surrogate error", "box_edge": "A parameter at a bound", "poorly_identified": "A poorly identified parameter", "Z_CC_zero": "Resistance below 40 Ω cm² (lowest 2% of its range)",
           "beyond_window": "Data beyond the time window", "correlated": "Strongly correlated parameters", "non_unique": "A second solution fits as well",
           "transport_load": "Transport load above 0.006 A m⁻¹", "rate_edge": "A curve at the edge of the rate range", "outside_domain": "Outside the trained domain (Θ > 0.03 A m⁻¹)"}
    zr = A9["resistance"] if A9 else None
    table("flags", ["Flag", "Cells (of 128)"], [(lab[k], v) for k, v in fl.items()],
          (f"The resistance flag marks a value within 2% of the range of Z (0–2,000 Ω cm²) from its lower bound: {zr['below_1_ohm_cm2']} of the {zr['cells_with_flag']} "
           f"flagged values are below 1 Ω cm² and {zr['from_1_to_40_ohm_cm2']} lie between 1 and {zr['largest_ohm_cm2']:.0f} Ω cm²." if zr else ""))


def classes():
    cc = A1["rate_fits"]["class_counts"]
    order = ["carbonate", "ether (dilute)", "LHCE", "HCE", "fluorinated", "other liquid", "polymer / solid", "not reported"]
    lab = {"carbonate": "Carbonate", "ether (dilute)": "Dilute ether", "LHCE": "LHCE", "HCE": "HCE", "fluorinated": "Fluorinated", "other liquid": "Other liquid",
           "polymer / solid": "Polymer or solid", "not reported": "Not reported"}
    body = [(lab[c], f"{cc[c]['fitted']} ({cc[c]['publications']})", cc[c]["within_25"], cc[c]["described"],
             f"{100 * cc[c]['described'] / cc[c]['fitted']:.0f}% ({100 * cc[c]['wilson95'][0]:.0f}–{100 * cc[c]['wilson95'][1]:.0f})") for c in order]
    body.append(("All", "128 (69)", 94, 54, "42%"))
    table("classes_fit", ["Electrolyte class", "Eligible cells (publications)", "Calibration-compatible", "All criteria", "Share, all criteria (Wilson 95% interval)"], body)
    L = A1["rate_fits"]["loading"]
    e = L["quartile_edges"]
    names = [f"≤ {e[0]:.2f}", f"{e[0]:.2f}–{e[1]:.2f}", f"{e[1]:.2f}–{e[2]:.2f}", f"> {e[2]:.2f}"]
    R = rows(RES / "a1_rate_cells.csv")
    Lv = np.array([num(r["loading_S_mg_cm2"]) for r in R]); ok = np.isfinite(Lv)
    idx = np.digitize(Lv[ok], e, right=True)
    des = np.array([r["described"] == "True" for r in R])[ok]; good = np.array([r["good"] == "True" for r in R])[ok]
    from figlib import wilson
    body = []
    for b in range(4):
        m = idx == b
        w = wilson(int(des[m].sum()), int(m.sum()))
        body.append((names[b], int(m.sum()), int(good[m].sum()), f"{int(des[m].sum())} ({100 * des[m].mean():.0f}%; {100 * w[0]:.0f}–{100 * w[1]:.0f})"))
    g, g2, g3 = L["gee_all_complete_cases"], L["gee_cells_with_known_electrolyte_class"], L["gee_outcome_calibration_within_25"]
    table("loading", ["Sulfur loading (mg_S cm⁻²)", "Cells", "Calibration-compatible", "All criteria (share; Wilson 95% interval)"], body,
          f"Logistic regression by generalized estimating equations, clustered by publication, per e-fold of loading: all {g['n']} cells with a reported loading ({L['publications']} publications), odds ratio {g['odds_ratio_per_e_fold']:.2f} ({g['ci95'][0]:.2f}–{g['ci95'][1]:.2f}), {peq(g['p'])}; "
          f"the {g2['n']} cells with a reported electrolyte class (model of the earlier draft), {g2['odds_ratio_per_e_fold']:.2f} ({g2['ci95'][0]:.2f}–{g2['ci95'][1]:.2f}), {peq(g2['p'])}; "
          f"outcome calibration-compatible, {g3['odds_ratio_per_e_fold']:.2f} ({g3['ci95'][0]:.2f}–{g3['ci95'][1]:.2f}), {peq(g3['p'])}.")


def short_el(t):
    import re
    t = re.sub(r"\s*\([^()]{28,}\)", "", t)
    return re.sub(r"\s+", " ", t).replace("LiPF6", "LiPF₆").replace("LiNO3", "LiNO₃").replace("Li2Se", "Li₂Se").strip(" ;,")


def pairs():
    P = rows(RES / "a3_z_pairs.csv")
    for p in P:
        for k in ("electrolyte_a", "electrolyte_b", "additives_a", "additives_b"):
            p[k] = short_el(p[k])
    body, full = [], []
    for n, p in enumerate(P, 1):
        pid = "_".join(p["a"].split("_")[:-1])
        doi = PAPERS.get(pid, {}).get("doi", "")
        note = []
        if "nan" in p["loading"]:
            note.append("loading not reported: resistance per model area")
        if "True" in p["box_edge"]:
            note.append("a parameter at a bound")
        if "non_unique" in p["flags_a"] + p["flags_b"]:
            note.append("fit not unique")
        dch, dd = num(p["dR_charge"]), num(p["dR_discharge"])
        dash = lambda v: sgn(v) if v == v else "–"
        body.append((f"E{n:02d}", f"{p['a'].split('_')[-1]} / {p['b'].split('_')[-1]}", sgn(num(p["dZ_stored"])), f"{num(p['z']):.1f}".replace("-", "−"),
                     sgn(num(p["dU0_2_mV"])), dash(dch), dash(dd)))
        full.append((f"E{n:02d}", pid, doi, p["kind"], p["a"], p["b"], p["electrolyte_a"], p["additives_a"], p["electrolyte_b"], p["additives_b"],
                     p["dZ_stored"], p["sd"], p["z"], p["dU0_2_mV"], p["dR_charge"], p["dR_discharge"], p["flags_a"], p["flags_b"], "; ".join(note)))
    z = A3["z_pairs"]
    table("z_pairs", ["Pair", "Cells A / B", "ΔZ (Ω cm²)", "ΔZ / SD", "ΔU₂ (mV)", "Δ charge slope (Ω cm²)", "Δ discharge slope (Ω cm²)"], body,
          f"Differences are cell B minus cell A in the order of the database. {z['abs_z_above_2']} of {z['pairs']} pairs have an absolute ΔZ above two standard deviations. Charge-branch slopes exist for {z['with_charge_slope']} pairs from {z['publications_with_charge_slope']} publications; "
          f"the sign agrees with ΔZ in {z['same_sign_as_charge_slope']} (rank correlation {z['spearman_charge'][0]:.2f}, {peq(z['spearman_charge'][1])}). "
          "The companion file companion/table_S22_electrolyte_pairs.csv identifies the publications, cells and electrolytes and lists the flags of each fit.")
    companion("table_S22_electrolyte_pairs",
              ["pair", "publication_id", "doi", "kind", "cell_A", "cell_B", "electrolyte_A", "additives_A", "electrolyte_B", "additives_B",
               "dZ_B_minus_A_ohm_cm2", "sd_ohm_cm2", "dZ_over_sd", "dU2_B_minus_A_mV", "d_charge_slope_ohm_cm2", "d_discharge_slope_ohm_cm2",
               "fit_flags_A", "fit_flags_B", "notes"], full)


def registration():
    f = A2["funnel"]; rj = f["rejection_reasons_later_cycles"]
    body = [("Groups of discharge curves of one cell, test and current (nominal ambient or temperature not reported)", f["groups_cell_test_current"]),
            ("With two or more cycles (of these, with a known current)", f"{f['with_two_or_more_cycles']} ({f['of_these_with_known_current']})"),
            ("With a reference at cycle 10 or later and a later cycle", f["with_reference_at_cycle_10_or_later_and_a_later_cycle"]),
            (f"Series remaining after the capacity filter ({ {1: 'one'}.get(f['series_removed_by_capacity_filter'], f['series_removed_by_capacity_filter']) } series removed)", f["series_built"]),
            ("Later cycles evaluated", f["later_cycles_attempted"]),
            ("Later cycles rejected across retained series", f["later_cycles_rejected"]),
            ("Of these: fewer than 70% of the points inside the reference / s at a bound / misfit above 25 mV", f"{rj['no_overlap_70pct']} / {rj['s_at_bound']} / {rj['rms_above_25mV']}"),
            ("Accepted later cycles", f["later_cycles_accepted"]),
            ("Series without an accepted later cycle", f["series_without_accepted_later_cycle"]),
            ("Accepted series (cells; publications)", f"{f['usable']} ({A2['base']['cells']}; {A2['base']['publications']})"),
            ("Reference cycle of the accepted series, quartiles", " / ".join(f"{v:.0f}" for v in f["usable_reference_cycle_q"])),
            ("Span of the accepted series in cycles, quartiles", " / ".join(f"{v:.0f}" for v in f["usable_span_q"])),
            ("Accepted series that span at least 20 cycles (publications)", f"{f['usable_with_span_20']} ({A2['base']['trend']['publications']})"),
            ("Series with at least 10% capacity fade (publications)", f"{A2['balance']['series']} ({A2['base']['fade10']['publications']})")]
    table("reg_funnel", ["Step", "Count"], body)
    b = A2["balance"]
    q = lambda k: f"{b[k][1]:.3f} ({b[k][0]:.3f} to {b[k][2]:.3f})".replace("-", "−")
    f10 = A2["base"]["fade10"]
    body = [("Observed loss F_obs", q("F_obs_q")), ("Capacity-scale term F_scale = 1 − s", q("F_scale_q")), ("Cut-off term F_cut = s(1 − x)", q("F_cut_q")), ("Remainder r_bal", q("r_bal_q")),
            ("Share of the scale term, F_scale / F_obs", f"{f10['share_scale_q'][1]:.3f} ({f10['share_scale_q'][0]:.3f} to {f10['share_scale_q'][2]:.3f}); interval of the median {f10['share_ci_pub_boot'][0]:.3f} to {f10['share_ci_pub_boot'][1]:.3f}"),
            ("Share of the cut-off term, F_cut / F_obs", f"{f10['share_cut_q'][1]:.3f} ({f10['share_cut_q'][0]:.3f} to {f10['share_cut_q'][2]:.3f})"),
            ("Ratio of sums, ΣF_scale / ΣF_obs and ΣF_cut / ΣF_obs", f"{b['sum_ratio_scale']:.2f} and {b['sum_ratio_cut']:.3f}"),
            ("Share of the scale term, series with a recorded current (series; publications)",
             f"{b['aggregations_of_the_share']['series_with_recorded_current']['median']:.3f} ({b['aggregations_of_the_share']['series_with_recorded_current']['series']}; {b['aggregations_of_the_share']['series_with_recorded_current']['publications']})"),
            ("Share of the scale term, median of the publication medians (publications)",
             f"{b['aggregations_of_the_share']['publication_weighted']['median']:.3f} ({b['aggregations_of_the_share']['publication_weighted']['publications']})"),
            ("Series with a share above 1 / below 0 / above 0.5", f"{b['share_above_1']} / {b['share_below_0']} / {b['share_above_0.5']}"),
            ("Series in which the shifted reference never reaches the end voltage (x = 1)", b["no_crossing_x_equal_1"]),
            ("Series with an absolute balance remainder above 0.05", b["abs_r_bal_above_0.05"]), ("Series with δ < 0 / with s > 1", f"{b['delta_negative']} / {b['s_above_1']}"),
            ("All 575 accepted later cycles: x = 1 / s > 1 / δ < 0", f"{b['all_later_cycles']['no_crossing']} / {b['all_later_cycles']['s_above_1']} / {b['all_later_cycles']['delta_negative']}")]
    table("balance", ["Quantity (125 series with at least 10% capacity fade)", "Median (quartiles) or count"], body)
    i = A2["identifiability"]
    body = [("Later cycles with a fixed support of at least 30 points", f"{i['with_fixed_support']} of {i['later_cycles']}"),
            ("Absolute difference in s between fixed and standard support, 95th percentile", f"{i['abs_diff_p95']:.3f}"),
            ("R.m.s. voltage change for a 5% change of s with δ re-optimized, median (quartiles)", f"{i['signal_5pct_mV_q'][1]:.1f} mV ({i['signal_5pct_mV_q'][0]:.1f}–{i['signal_5pct_mV_q'][2]:.1f})"),
            ("Cycles with this change below 5 mV / below 2 mV", f"{i['signal_below_5mV']} / {i['signal_below_2mV']}"),
            ("Condition number of the scaled two-column sensitivity matrix, median (quartiles)", f"{i['cond_scaled_q'][1]:.1f} ({i['cond_scaled_q'][0]:.1f}–{i['cond_scaled_q'][2]:.1f})"),
            ("Full width of the interval of s for 3 / 5 / 10 mV noise, median", f"{i['interval_width_noise_3mV_q'][1]:.3f} / {i['interval_width_noise_5mV_q'][1]:.3f} / {i['interval_width_noise_10mV_q'][1]:.3f}"),
            ("Cycles with a half-width above 0.05 for 3 / 5 / 10 mV noise", f"{i['interval_half_width_above_0.05_noise_3mV']} / {i['interval_half_width_above_0.05_noise_5mV']} / {i['interval_half_width_above_0.05_noise_10mV']}"),
            ("Cycles with an interval open inside the profiled range for 3 / 5 / 10 mV noise", f"{i['interval_open_noise_3mV']} / {i['interval_open_noise_5mV']} / {i['interval_open_noise_10mV']}"),
            ("Held-out misfit in blocked cross-validation, median: s and δ / δ only / s only", f"{i['cv_rms_mV_q']['both'][1]:.1f} / {i['cv_rms_mV_q']['shift'][1]:.1f} / {i['cv_rms_mV_q']['scale'][1]:.1f} mV"),
            ("Cycles in which s and δ predict better than δ only / than s only", f"{100 * i['cv_both_better_than_shift']:.0f}% / {100 * i['cv_both_better_than_scale']:.0f}%")]
    table("identifiability", ["Quantity", "Value"], body)
    names = [("base", "Settings of the main text"), ("overlap_0.80", "Overlap of at least 80%"), ("overlap_0.90", "Overlap of at least 90%"), ("window_5_80", "Window 5–80% of the end capacity"),
             ("window_10_85", "Window 10–85%"), ("window_5_95", "Window 5–95%"), ("fixed_support", "Fixed support for all trial s"), ("reference_cycle_5", "Reference at cycle 5 or later"),
             ("reference_cycle_20", "Reference at cycle 20 or later"), ("stated_ambient_only", "Tests with a stated temperature of 15–35 °C only"), ("curves_without_quality_flag", "Curves without a quality flag only")]
    body = []
    for k, lab in names:
        d = A2["base"] if k == "base" else A2["sensitivity"][k]
        m, c = d["trend"]["modified"], d["trend"]["carbonate"]
        body.append((lab, f"{d['series']} ({d['publications']})", f"{d['fade10']['series']}", f"{d['fade10']['share_scale_q'][1]:.3f} ({d['fade10']['share_scale_q'][0]:.2f}–{d['fade10']['share_scale_q'][2]:.2f})",
                     f"{m['median'][0]:.1f} vs {m['median'][1]:.1f} ({m['n'][0]} vs {m['n'][1]}); {peq(m['p_publication_medians'])}", f"{c['median'][0]:.1f} vs {c['median'][1]:.1f}; {peq(c['p_publication_medians'])}"))
    k = A2["sensitivity"]["identifiability_screen_later_cycles"]
    table("sensitivity", ["Setting", "Accepted series (publications)", "Series with ≥ 10% fade", "Share of the scale term, median (quartiles)", "Modified vs other SPAN, % per 100 cycles (series); p", "Carbonate vs other classes, % per 100 cycles; p"], body,
          f"p-values are Mann–Whitney tests on the medians of each publication. The class contrast leaves out the series without a reported electrolyte. Keeping only later cycles whose interval of s for 5 mV noise is narrower than ±0.05 ({k['later_cycles_kept']} cycles, {k['series_kept']} series) gives a median share of {k['fade10']['share_scale_q'][1]:.3f}.")


def stress():
    R = rows(RES / "a4_stress_rows.csv")
    order = []
    for r in R:
        if r["scenario"] not in order:
            order.append(r["scenario"])
    body = []
    for sc in order:
        rr = [r for r in R if r["scenario"] == sc]
        g = lambda k: np.array([num(r[k]) for r in rr])
        def rng(v, d):
            v = v[np.isfinite(v)]
            if not len(v):
                return "not evaluated"
            a, b = (round(float(x), d) + 0.0 for x in (v.min(), v.max()))
            return (f"{a:.{d}f}" if a == b else f"{a:.{d}f} to {b:.{d}f}").replace("-", "−")
        st = g("s_true")
        body.append((sc.replace("Ohm cm2", "Ω cm²").replace("x0", "× 0").replace("x1", "× 1").replace("x2", "× 2").replace(" -", " −").replace("inactive 0.25 and resistance 50, ", "aged case*, ").replace(" (40 draws)", ""), f"{st[0]:.2f}" if np.ptp(st) < 1e-9 else rng(st, 2), rng(g("s"), 3), rng(g("delta_mV"), 0), rng(g("rms_mV"), 1),
                     rng(g("F_obs"), 2), rng(g("F_cut"), 2), rng(g("r_bal"), 3)))
    table("stress", ["Change imposed on the simulated cell or curve", "Imposed scale", "s", "δ (mV)", "Misfit (mV)", "F_obs", "F_cut", "r_bal"], body,
          "Each row gives the range over two cathodes (67 µm and 140 µm, f = 3), two sets of reaction parameters and two currents (0.5 and 1 C). *Aged case: inactive fraction 0.25 and series resistance 50 Ω cm². Rows with noise give the range of the means over 40 draws; the standard deviations of s are 0.002, 0.005 and 0.009 for 2, 5 and 10 mV.")
    c = A4["convergence"]
    body = [(f"{x['geo']['L_cat_um']:.0f} µm, f = {x['geo']['f']:g}, {x['rate']:g} C", f"{x['theta_A_m']:.2g}", f"{x['20x10']['rms_vs_80x40_mV']:.2f}", f"{x['40x20']['rms_vs_80x40_mV']:.2f}", f"{x['20x10_rtol1e-8']['rms_vs_80x40_mV']:.2f}",
             f"{100 * abs(x['20x10']['Q_end'] / x['80x40']['Q_end'] - 1):.3f}%", f"{x['20x10']['wall_s']:.1f} s") for x in c]
    table("mesh", ["Case", "Θ (A m⁻¹)", "20 × 10 volumes (mV)", "40 × 20 volumes (mV)", "20 × 10, tolerance 10⁻⁸ (mV)", "End capacity, 20 × 10 against 80 × 40", "Wall time, 20 × 10"], body,
          "R.m.s. voltage difference from the solution with 80 cathode and 40 separator volumes, outside the last 5% of the discharge.")


def fade():
    fd = A3["fade"]
    def row(name, k, extra=""):
        d = fd[k]
        mx = d["mixed_normal_scores"]
        return (name, f"{d['n'][0]} vs {d['n'][1]}", f"{d['publications'][0]} vs {d['publications'][1]} ({d['publications_in_both_groups']} in both)", f"{d['median'][0]:.1f} vs {d['median'][1]:.1f}",
                f"{sgn(d['difference_of_medians'], 1)} ({sgn(d['difference_ci95_publication_bootstrap'][0], 1)} to {sgn(d['difference_ci95_publication_bootstrap'][1], 1)})",
                pf(mx["p"]), pf(d["p_mann_whitney_publication_medians"]), pf(d["p_permutation_between_publications"]["p"]), pf(d["p_mann_whitney_series"]))
    body = [row("Modified vs all other series (capacity-scale loss)", "modified_vs_rest"), row("Modified vs stated unmodified only", "modified_vs_stated_unmodified"),
            row("Modifier not reported vs stated unmodified", "not_reported_vs_stated_unmodified"), row("Se or Te vs all other unmodified", "Se_Te_vs_rest_unmodified"),
            row("Other modifier vs all other unmodified", "other_modifier_vs_rest_unmodified"), row("Se or Te vs other modifier", "Se_Te_vs_other_modifier"),
            row("Modified vs all other series (capacity loss)", "modified_vs_rest_capacity_loss"), row("Modified vs all other series (voltage translation, mV per 100 cycles)", "modified_vs_rest_voltage_translation"),
            row("Carbonate vs all other known classes", "carbonate_vs_other"),
            row("Carbonate vs all other series, including the 3 without a reported electrolyte", "carbonate_vs_other_including_unknown_class"),
            row("Carbonate vs other liquids", "carbonate_vs_other_liquids"), row("Polymer or solid vs all other known classes", "polymer_solid_vs_rest"),
            row("Polymer or solid vs all other series, including the 3 without a reported electrolyte", "polymer_solid_vs_rest_including_unknown_class")]
    for h in ("50", "100", "200"):
        d = fd["common_horizon"][h]
        for nm, k in (("Modified vs other", "modified"), ("Carbonate vs other", "carbonate")):
            x = d[k]
            body.append((f"{nm}: loss of s at {h} cycles after the reference (%)", f"{x['n'][0]} vs {x['n'][1]}", f"{x['publications'][0]} vs {x['publications'][1]} ({x['publications_in_both_groups']} in both)", f"{x['median'][0]:.2f} vs {x['median'][1]:.2f}",
                         f"{sgn(x['difference_of_medians'], 1)} ({sgn(x['difference_ci95_publication_bootstrap'][0], 1)} to {sgn(x['difference_ci95_publication_bootstrap'][1], 1)})",
                         pf(x["mixed_normal_scores"]["p"]), pf(x["p_mann_whitney_publication_medians"]), pf(x["p_permutation_between_publications"]["p"]), pf(x["p_mann_whitney_series"])))
    adj = fd["modified_vs_rest"]["mixed_adjusted_span_ref_polymer"]
    head = ["contrast", "series_first_vs_second", "publications_first_vs_second", "medians_first_vs_second", "difference_of_medians_points_95ci",
            "p_mixed_model_normal_scores", "p_mann_whitney_publication_medians", "p_permutation_between_publications", "p_mann_whitney_series"]
    companion("table_S25_contrasts_full", head, [(r[0].replace("all other unmodified", "combined comparison group"), *r[1:]) for r in body])
    pick = (("Modified vs combined controls", 0), ("Modified vs stated unmodified", 1), ("Unspecified vs stated unmodified", 2), ("Se or Te vs other modifiers", 5),
            ("Carbonate vs other known classes", 8), ("Carbonate vs other liquids", 10), ("Polymer or solid vs other known classes", 11),
            ("Modified vs controls, 50 cycles", 13), ("Modified vs controls, 100 cycles", 15), ("Modified vs controls, 200 cycles", 17))
    short = [(name, body[k][1], body[k][3], body[k][4], body[k][5], body[k][6], body[k][7]) for name, k in pick]
    table("contrasts", ["Comparison", "Series", "Medians", "Difference (95% CI)", "Mixed model p", "Study medians p", "Permutation p"], short,
          f"Unless stated, the outcome is the capacity-scale loss in percent of s per 100 cycles; differences are in percentage points, first group minus second. The mixed model uses normal scores of the outcome and a random intercept per publication. "
          f"Adjusted for the logarithm of the length of the test, the logarithm of the reference cycle and an indicator of polymer or solid electrolytes, the coefficient of modification is {adj['beta']:.2f} ({adj['ci95'][0]:.2f} to {adj['ci95'][1]:.2f}), {peq(adj['p'])}. "
          "The full set of tests is in companion/table_S25_contrasts_full.csv.".replace("-", "−").replace("table_S25_contrasts_full.csv", "table_S25_contrasts_full.csv"))
    lab = {"not_reported": "Modifier not reported", "unmodified_stated": "Stated unmodified", "Se": "Selenium", "Te": "Tellurium", "other": "Other modifier"}
    body = [(lab[k], fd["materials_by_label"][k], fd["series_by_label"][k], fd["publications_by_label"][k], f"{fd['median_by_label'][k]:.1f}") for k in ("not_reported", "unmodified_stated", "Se", "Te", "other")]
    table("labels", ["Label of the SPAN material", "Materials (of 831)", "Series (of 263)", "Publications", "Median capacity-scale loss (% per 100 cycles)"], body)
    ct = fd["class_table"]
    order = ["carbonate", "ether (dilute)", "LHCE", "HCE", "fluorinated", "other liquid", "polymer / solid", "not reported"]
    nm = {"carbonate": "Carbonate", "ether (dilute)": "Dilute ether", "LHCE": "LHCE", "HCE": "HCE", "fluorinated": "Fluorinated", "other liquid": "Other liquid", "polymer / solid": "Polymer or solid", "not reported": "Not reported"}
    body = [(nm[c], f"{ct[c]['n']} ({ct[c]['publications']})", f"{ct[c]['s_loss_100'][1]:.1f} ({ct[c]['s_loss_100'][0]:.1f} to {ct[c]['s_loss_100'][2]:.1f})".replace("-", "−"), f"{ct[c]['q_loss_100']:.1f}", f"{ct[c]['dV_100']:.0f}", f"{ct[c]['span']:.0f}") for c in order if c in ct]
    table("classes_fade", ["Electrolyte class", "Series (publications)", "Capacity-scale loss, % per 100 cycles, median (quartiles)", "Capacity loss, % per 100 cycles", "Voltage translation, mV per 100 cycles", "Median length (cycles)"], body)
    bs = fd["by_span"]
    body = [(f"{b['span'][0]}–{b['span'][1] - 1}" if b["span"][1] < 4000 else f"≥ {b['span'][0]}", b["n"], f"{b['median_all']:.1f}", f"{b['n'] - b['n_modified']} / {b['n_modified']}", f"{b['median_unmodified']:.1f} / {b['median_modified']:.1f}") for b in bs]
    table("by_span", ["Length of the test after the reference (cycles)", "Series", "Median capacity-scale loss (% per 100 cycles)", "Series: other / modified", "Median: other / modified"], body)
    P = A3["pairs_modified"]["rows"]
    body, full = [], []
    cl = {"unmodified_stated": "stated", "not_reported": "unspecified"}
    for n, p in enumerate(sorted(P, key=lambda r: (r["paper"], r["modified_cell"], r["control_cell"], num(r["i_mA_g_modified"]))), 1):
        doi = PAPERS.get(p["paper"], {}).get("doi", "")
        i = p["i_mA_g_modified"]
        body.append((f"M{n:02d}", f"{p['modified_cell'].split('_')[-1]} / {p['control_cell'].split('_')[-1]}", cl[p["control_label"]],
                     {"Se": "Se", "Te": "Te", "other": "other"}[p["modifier"]], "NR" if (i is None or i != i) else f"{i:g}", f"{p['ref_cycle']:.0f} / {p['cycle']:.0f}",
                     sgn(100 * p["d_scale"], 1), sgn(100 * p["d_capacity"], 1), sgn(p["d_voltage_mV"], 0)))
        full.append((f"M{n:02d}", p["paper"], doi, p["modified_cell"], p["control_cell"], cl[p["control_label"]], p["modifier"],
                     p.get("modified_test", ""), p.get("control_test", ""), p["i_mA_g_modified"], p["i_mA_g_control"], p["basis_modified"], p["basis_control"],
                     p["ref_cycle"], p["cycle"], 100 * p["d_scale"], 100 * p["d_capacity"], p["d_voltage_mV"]))
    pm = A3["pairs_modified"]; ex = pm["explicit_controls_only"]
    table("pairs_modified", ["Pair", "Cells", "Control status", "Modifier", "Current (mA g⁻¹)", "Cycles", "Δs (pp)", "ΔQ (pp)", "Δδ (mV)"], body,
          f"Differences are modified minus control at the last common cycle. The modified cell has the larger capacity scale in {pm['pairs_modified_higher_scale']} of {pm['pairs']} pairs and in the median of {pm['publication_medians_positive_scale']} of {pm['publications']} publications (sign test over publications p = {pm['sign_test_p_publications']:.4f}). "
          f"Median over publications: {pm['median_over_publications_scale_points']:.1f} points of s and {pm['median_over_publications_capacity_points']:.1f} points of capacity; median over pairs: {pm['median_over_pairs_scale_points']:.1f} and {pm['median_over_pairs_capacity_points']:.1f}. Sign test for the voltage translation p = {pm['voltage_sign_test_p']:.2f}. "
          f"With the {ex['pairs']} pairs whose control is stated to be unmodified ({ex['publications']} publications), the median is positive in {ex['publication_medians_positive_scale']} of {ex['publications']} publications (p = {ex['sign_test_p_publications']:.3f}), with a median of {ex['median_over_publications_scale_points']:.1f} points of s. "
          f"Reported currents are matched within an absolute log ratio of 0.11; {pm['pairs_with_both_currents_missing']} pairs lack both currents and {pm['pairs_with_different_mass_basis']} compare different mass bases. "
          "The companion file companion/table_S28_modifier_pairs.csv identifies the publications and cells and gives the tests, currents and mass bases.")
    companion("table_S28_modifier_pairs",
              ["pair", "publication_id", "doi", "modified_cell", "control_cell", "control_status", "modifier", "modified_test", "control_test",
               "current_modified_mA_g", "current_control_mA_g", "mass_basis_modified", "mass_basis_control", "reference_cycle", "last_common_cycle",
               "d_capacity_scale_points_modified_minus_control", "d_relative_capacity_points", "d_voltage_shift_mV"], full)
    S = A3["screen_48_tests"]
    pl = {"lnspan": "Length of the test (log)", "doped": "Modifier in the SPAN", "S_content": "Sulfur content", "SeTe": "Selenium or tellurium", "synthesis_T": "Synthesis temperature",
          "polymer_solid": "Polymer or solid electrolyte", "lnLi": "Lithium thickness (log)", "year_": "Year of publication", "lncurrent": "Specific current (log)", "lnref": "Reference cycle (log)",
          "carbonate": "Carbonate electrolyte", "ether": "Dilute ether electrolyte", "lnloading": "Sulfur loading (log)", "lnareal": "Areal current (log)", "lnES": "Electrolyte to sulfur ratio (log)", "temperature": "Stated cell temperature"}
    preds = sorted(pl, key=lambda k: min(x["p"] for x in S if x["predictor"] == k and x["outcome"] == "s_loss_100"))
    body = []
    for k in preds:
        cells = []
        n = None
        for o in ("s_loss_100", "q_loss_100", "dV_100"):
            x = [y for y in S if y["predictor"] == k and y["outcome"] == o][0]
            n = x["n"]; pp = x["papers"]
            cells.append(f"{sgn(x['slope'], 2)}; {peq(x['p'])}; " + ("q < 0.005" if x["q_BH"] < 0.005 else f"q = {x['q_BH']:.3f}" if 0.01 <= x["q_BH"] < 0.02 else f"q = {x['q_BH']:.2f}"))
        body.append((pl[k], f"{n} ({pp})", *cells))
    companion("table_S29_screen_48_tests", ["outcome", "predictor", "series", "publications", "standardized_slope", "ci95_low", "ci95_high", "p", "q_benjamini_hochberg", "spearman"],
              [(x["outcome"], x["predictor"], x["n"], x["papers"], x["slope"], x["ci95"][0], x["ci95"][1], x["p"], x["q_BH"], x.get("spearman")) for x in S])
    table("screen", ["Predictor", "Series (publications)", "Capacity-scale loss", "Capacity loss", "Voltage translation"], body,
          "Each entry is the standardized slope of a mixed model on normal scores of outcome and predictor with a random intercept per publication, its p-value and the Benjamini–Hochberg q-value over the family of 48 tests (16 predictors × 3 outcomes).")
    sc = A3["sulfur_content"]
    f = lambda d: f"{sgn(d['slope_mV_per_wt'], 1)} ({sgn(d['ci95'][0], 1)} to {sgn(d['ci95'][1], 1)}); {peq(d['p'])}"
    ws = sc["within_sample"]; pp = sc["per_publication_slopes"]; wt = sc["with_synthesis_temperature"]
    body = [("Random intercept per publication", f(sc["random_intercept"]), f"{sc['cells']} cells, {sc['publications']} publications"),
            ("Between publications (publication mean of the sulfur content)", f(sc["between_publication"]), f"{sc['publications']} publications"),
            ("Within publications (deviation from the publication mean)", f(sc["within_publication"]), f"{ws['cells']} cells in {ws['publications']} publications with two or more sulfur contents"),
            ("Slopes of single publications with a range of at least 1 wt %", f"{pp['positive']} of {pp['n']} positive; median {sgn(pp['median_slope'], 1)}", f"{pp['n']} publications"),
            ("Joint model with the synthesis temperature: sulfur content", f(wt["S"]), f"{wt['n']} cells"),
            ("Joint model with the synthesis temperature: temperature (mV per °C)", f"{sgn(wt['T']['slope_mV_per_wt'], 2)} ({sgn(wt['T']['ci95'][0], 2)} to {sgn(wt['T']['ci95'][1], 2)}); {peq(wt['T']['p'])}", f"{wt['n']} cells"),
            ("Gap between the branches against the sulfur content", f(sc["gap_vs_S"]), f"{sc['cells']} cells")]
    table("sulfur", ["Model", "Slope of V_mid (mV per wt % of sulfur)", "Sample"], body)
    fc, f6 = A3["first_cycle"], A6["first_cycle"]
    r = fc["reported_per_g_sulfur_only"]; cv = fc["converted_with_reported_sulfur_content"]
    body = [("Cells with a first cycle and a cycle between 2 and 5 of the same test (publications)", f"{f6['cells_with_ratio']} ({f6['publications_with_ratio']})"),
            ("First discharge capacity / capacity of the later cycle, median (quartiles)", f"{f6['ratio_q'][1]:.2f} ({f6['ratio_q'][0]:.2f}–{f6['ratio_q'][2]:.2f})"),
            (f"Mass basis of {fc['cells']} first-cycle records (SPAN / sulfur / unspecified / S+Se / S+Te / other)", f"{fc['basis_of_first_cycle_curves']['SPAN']} / {fc['basis_of_first_cycle_curves']['S']} / {fc['basis_of_first_cycle_curves']['NR']} / {fc['basis_of_first_cycle_curves']['S+Se']} / {fc['basis_of_first_cycle_curves']['S+Te']} / 4"),
            (f"First discharge reported per gram of sulfur ({r['cells']} records in {r['publications']} publications, {r['with_valid_capacity']} valid capacities)",
             f"{r['q1_per_gS_q'][1]:,.0f} mAh g_S⁻¹ ({r['q1_per_gS_q'][0]:,.0f}–{r['q1_per_gS_q'][2]:,.0f}). Above 1,675 mAh g_S⁻¹ in {r['above_1675']} of {r['with_valid_capacity']} cases ({100 * r['share_above_1675']:.0f}%)."),
            ("First discharge, converted from another basis with the reported sulfur content (cells)", f"{cv['q1_per_gS_q'][1]:,.0f} mAh g_S⁻¹; {100 * cv['share_above_1675']:.0f}% above 1,675 ({cv['cells']})"),
            ("First discharge, all cells with a sulfur basis (cells)", f"{fc['q1_per_gS_q'][1]:,.0f} mAh g_S⁻¹; {100 * fc['share_above_1675']:.0f}% above 1,675 ({fc['with_q1_per_gS']})"),
            ("Change of the mean discharge / charge voltage from cycle 1 to the later cycle, cells with both branches", f"{sgn(f6['discharge_voltage_change_mV_median_both'], 0)} / {sgn(f6['charge_voltage_change_mV_median_both'], 0)} mV ({f6['cells_with_both_voltage_changes']} cells)"),
            ("Dilute ether with LiNO₃: ratio (cells; publications)", f"{f6['dilute_ether_by_LiNO3']['True']['ratio_median']:.2f} ({f6['dilute_ether_by_LiNO3']['True']['cells']}; {f6['dilute_ether_by_LiNO3']['True']['publications']})"),
            ("Dilute ether without LiNO₃: ratio (cells; publications)", f"{f6['dilute_ether_by_LiNO3']['False']['ratio_median']:.2f} ({f6['dilute_ether_by_LiNO3']['False']['cells']}; {f6['dilute_ether_by_LiNO3']['False']['publications']})")]
    table("first_cycle", ["Quantity", "Value"], body)
    v = A6["fitted_Z_vs_charge_branch_slope"]
    body = [(lab, f"{v[k]['cells']} ({v[k]['publications']})", f"{v[k]['spearman']:.2f} ({v[k]['spearman_ci95_publication_bootstrap'][0]:.2f}–{v[k]['spearman_ci95_publication_bootstrap'][1]:.2f})",
             f"{v[k]['median_Z']:.0f} / {v[k]['median_slope']:.0f}", f"{v[k]['Z_over_slope_q'][1]:.2f} ({v[k]['Z_over_slope_q'][0]:.2f}–{v[k]['Z_over_slope_q'][2]:.2f})", v[k]["Z_below_1"])
            for k, lab in (("all_fitted", "All eligible cells with charge curves"), ("calibration_compatible", "Calibration-compatible"), ("all_criteria", "All applicability criteria"))]
    table("z_charge", ["Cells", "Cells (publications)", "Rank correlation (interval, resampling publications)", "Median Z / median slope (Ω cm²)", "Z / slope, median (quartiles)", "Cells with Z < 1 Ω cm²"], body)


def flag_sensitivity():
    F = jl(RES / "a7_flag_sensitivity.json")
    sel = [("all", "All cells"), ("without_poorly_identified_or_box_edge", "Without 'poorly identified' or 'parameter at a bound'"),
           ("without_any_flag_except_misfit", "Strict screen")]
    body = []
    a = F["fig4a_resistance_vs_charge_branch"]["all_criteria"]
    for k, lab in sel:
        x = a[k]
        body.append(("Figure 5a: rank correlation of Z with the charge-branch slope (cells meeting all criteria)", lab, f"{x['cells']} ({x['publications']})",
                     f"{x['spearman']:.2f} ({x['spearman_ci95_publication_bootstrap'][0]:.2f}–{x['spearman_ci95_publication_bootstrap'][1]:.2f})"))
    b = F["fig4b_electrolyte_pairs"]
    for k, lab in sel:
        x = b[k]
        body.append(("Figure 5b: electrolyte pairs (both cells)", lab, f"{x['pairs']} pairs ({x['publications']})",
                     f"{x['abs_z_above_2']} with ΔZ beyond ±2 sd; charge branch of the same sign in {x['same_sign_as_charge_slope']} of {x['with_charge_slope']}"))
    c = F["fig5b_class_effects"]["U0_1_mV"]
    for k, lab in sel:
        x = c[k]; e = x.get("effects_vs_carbonate", {}).get("ether (dilute)")
        body.append(("Figure 6b: U₁, dilute ether minus carbonate (mV)", lab, f"{x['cells']} ({x['publications']})",
                     (f"{sgn(e[0], 0)} ({sgn(e[1], 0)} to {sgn(e[2], 0)}); {peq(e[3])}" if e else "not estimable")))
    table("flag_sensitivity", ["Result", "Cells", "Cells or pairs (publications)", "Estimate (95% interval)"], body,
          f"Flags of the fitting tool among the {F['cells_meeting_all_criteria']} cells that meet all criteria: poorly identified {F['flag_counts_in_these_cells']['poorly_identified']}, "
          f"parameter at a bound {F['flag_counts_in_these_cells']['box_edge']}, resistance near its lower bound {F['flag_counts_in_these_cells']['Z_CC_zero']}, correlated {F['flag_counts_in_these_cells']['correlated']}, "
          f"not unique {F['flag_counts_in_these_cells']['non_unique']}, beyond the window {F['flag_counts_in_these_cells']['beyond_window']}, transport load {F['flag_counts_in_these_cells']['transport_load']}, rate at the edge {F['flag_counts_in_these_cells']['rate_edge']}. "
          f"{F['cells_by_selection']['without_poorly_identified_or_box_edge']} cells carry neither of the first two and {F['cells_by_selection']['without_any_flag_except_misfit']} pass the strict screen (no flag other than the misfit flag). "
          "The misfit flag fires above 5 mV in every fit and is not a criterion. Figure 6a uses measured voltages and no fitted parameter.")


def review_checks():
    """Tables S31-S35: checks added in the revision (analysis/a9_review_checks.py)."""
    if not A9:
        print("review checks: a9_review_checks.json not found, Tables S31-S35 kept as stored")
        return
    d = A9["deviations"]
    lab = [("geometry_refitted_with_u", "Fit repeated after the capacity-scale check"),
           ("data_beyond_time_window", "Fitted data beyond the time window of the surrogate"),
           ("pooled_tests", "Rate curves pooled from several tests of the cell"),
           ("fitted_curves_from_different_tests", "of these, the two fitted curves come from different tests"),
           ("mass_basis_unknown", "Mass basis of the capacity not stated (taken as given)"),
           ("geometry_set_to_a_limit", "Thickness or f set to a limit of the trained range"),
           ("separator_not_polyolefin", "Separator reported and not a polyolefin"),
           ("fitted_curve_labeled_cycle_1", "A fitted curve labelled cycle 1")]
    c = d["categories"]
    body = [(t, c[k]["cells"], c[k]["calibration_compatible"], c[k]["all_criteria"], c[k]["interpolation_tested"]) for k, t in lab]
    a, w = d["all_cells"], d["without_pooled_limit_or_cycle1"]
    body += [("All eligible cells", a["eligible"], a["calibration_compatible"], a["all_criteria"], a["interpolation_tested"]),
             ("Without pooled tests, geometry at a limit and cycle-1 curves", w["eligible"], w["calibration_compatible"], w["all_criteria"], w["interpolation_tested"])]
    ta, tw, th, ho = a["loading_trend"], w["loading_trend"], d["thickness"], d["held_out_currents"]
    fr = d["fit_repeated"]
    la = d["loading_and_surrogate_accuracy"]
    hl, tl, tn = la["highest_loading_group"], la["trend_theta_le_0.006"], la["trend_without_solver_check"]
    table("deviations", ["Property of the fit", "Cells (of 128)", "Calibration-compatible", "All criteria", "Of these, interpolation tested"], body,
          f"A cell can appear in several rows. The fit is repeated when the fitted u differs from its first estimate by more than about 5%: "
          f"in {fr['loading_rescaled_with_u']} of the {fr['cells']} cells the loading of the model cell is the loading on the capacity basis multiplied by u and changes with it, "
          f"and in {fr['loading_assumed_same_geometry']} cells the loading is assumed, so the model cell is the same in the repeated fit. Odds ratio of meeting all criteria per e-fold of sulfur loading: {ta['odds_ratio_per_efold']:.2f} "
          f"({ta['ci95'][0]:.2f}–{ta['ci95'][1]:.2f}, {peq(ta['p'])}; {ta['cells']} cells) for all cells and {tw['odds_ratio_per_efold']:.2f} "
          f"({tw['ci95'][0]:.2f}–{tw['ci95'][1]:.2f}, {peq(tw['p'])}; {tw['cells']} cells) without the {w['cells_left_out']} cells of the last row. "
          f"A reported thickness is kept in {th['kept']} of {th['reported']} cells and changed in {th['recalculated']}, where f or the thickness is at a limit of the trained range. "
          f"Of the {ho['total']} currents that were not fitted, {ho['scored']} have a scored prediction and {ho['not_scored']} lie outside the rate range or the time window. "
          f"In the highest loading group, {hl['fail_solver_check']} of {hl['cells']} cells fail the solver check and none of the {hl['with_interpolated_prediction']} cells with an interpolated prediction "
          f"meets all criteria. For the {tl['cells']} cells with Θ ≤ 0.006 A m⁻¹ the odds ratio is {tl['odds_ratio_per_efold']:.2f} ({tl['ci95'][0]:.2f}–{tl['ci95'][1]:.2f}, {peq(tl['p'])}); "
          f"without the solver check as a criterion it is {tn['odds_ratio_per_efold']:.2f} ({tn['ci95'][0]:.2f}–{tn['ci95'][1]:.2f}, {peq(tn['p'])}).", cap=44)
    k = A9["capacity"]
    body = []
    for key, t in (("all_criteria", "Cells that meet all criteria"), ("eligible", "All eligible cells")):
        x = k[key]
        body.append((t, x["cells"], f"{100 * x['median_loss_measured']:.1f}", f"{100 * x['median_loss_solver']:.1f}", f"{x['cells_losing_more_than_5pct']}; {100 * x['median_share_explained']:.0f}%",
                     f"{x['solver_over_measured_slow_q'][1]:.2f} ({x['solver_over_measured_slow_q'][0]:.2f}–{x['solver_over_measured_slow_q'][2]:.2f})",
                     f"{x['solver_over_measured_fast_q'][1]:.2f} ({x['solver_over_measured_fast_q'][0]:.2f}–{x['solver_over_measured_fast_q'][2]:.2f})"))
    table("capacity_error", ["Cells", "n", "Measured loss of end capacity between the two fitted currents, median (%)", "Loss in the solver at the fitted parameters, median (%)",
                             "Cells losing more than 5%; median share of the loss reproduced", "Solver / measured end capacity, slow current", "Solver / measured end capacity, fast current"], body,
          "The measured end capacity is the last fitted point divided by 0.90; the solver runs to 1.0 V, whereas the cut-off voltages of the experiments differ. "
          "The applicability criteria test the voltage over the fitted range and not the end capacity.", cap=22)
    b = A9["baseline"]
    body = []
    for key, t in (("interpolation_all", "Interpolation, all eligible cells"), ("interpolation_cells_meeting_all_criteria", "Interpolation, cells that meet all criteria"),
                   ("extrapolation_all", "Extrapolation, all eligible cells"), ("extrapolation_cells_meeting_all_criteria", "Extrapolation, cells that meet all criteria")):
        x = b[key]
        body.append((t, f"{x['predictions']} ({x['cells']})", f"{x['median_model_mV']:.1f}", f"{x['median_linear_mV']:.1f}", f"{x['median_log_mV']:.1f}",
                     f"{100 * x['model_within_25mV']:.0f}% / {100 * x['linear_within_25mV']:.0f}%", f"{x['model_better_than_linear']} of {x['predictions']}"))
    cc, ex = b["calibration_compatible_cells_with_interpolation"], b["extrapolation_cells_meeting_all_criteria"]
    table("baseline", ["Predictions", "Predictions (cells)", "Model, median RMSE (mV)", "Linear in current (mV)", "Linear in log current (mV)", "Within 25 mV: model / linear", "Model better than linear"], body,
          f"The comparison curves are obtained from the two fitted experimental curves alone: at each capacity the voltage is interpolated or extrapolated linearly in the current or in its logarithm. "
          f"The three predictions are scored on the same points, the capacities reached by both fitted curves (median {100 * b['interpolation_all']['median_share_of_points']:.0f}% of the points of an "
          f"interpolated curve), so the model errors differ slightly from those of Figure 4b. Of the {cc['cells']} calibration-compatible cells with an interpolated prediction, every prediction is within "
          f"25 mV in {cc['all_within_25mV_model']} with the model and in {cc['all_within_25mV_linear']} with the linear interpolation. Of the {ex['cells']} cells that meet all criteria and have an "
          f"extrapolated prediction, {ex['cells_above_25mV_at_least_once']} exceed 25 mV at least once.", cap=26)
    r = A9["rate_share"]
    body = []
    for key, t in (("5x", "Rate tests, 5 times the lowest current"), ("10x", "Rate tests, 10 times the lowest current")):
        x = r[key]
        for thr in ("10", "23"):
            y = x[f"loss_at_least_{thr}pct"]
            body.append((t, f"≥ {thr}%", f"{y['cells']} cells", f"{y['median_share_of_scale']:.2f} ({y['ci95_publications'][0]:.2f}–{y['ci95_publications'][1]:.2f})"))
    cy, bl = r["cycling_reference"], A9["balance"]
    body += [("Cycling series (Table S14)", "≥ 10%", f"{cy['series']} series", f"{cy['median_share_of_scale']:.2f}"),
             ("Cycling series", "≥ 23%", f"{cy['series_with_loss_at_least_23pct']} series", f"{cy['median_share_of_scale_loss_at_least_23pct']:.2f}"),
             ("Cycling series, cut-off term taken first", "≥ 10%", f"{bl['series']} series", f"{bl['share_scale_cut_first_q'][1]:.2f} ({bl['share_scale_cut_first_q'][0]:.2f}–{bl['share_scale_cut_first_q'][2]:.2f})")]
    x5 = r["5x"]
    table("rate_share", ["Curves compared", "Relative capacity loss", "n", "Share of the loss in the capacity scale, (1 − s)/F_obs, median"], body,
          f"In a rate test each curve is registered on the curve at the lowest current of the same test, without a limit on the misfit; in cycling the curves of a cell and test are grouped by current when it is reported and the reference is an earlier cycle of the group. "
          f"Intervals of the rate tests are 95% intervals from resampling publications; for the last row the quartiles are given. At five times the lowest current {x5['cells']} cells from "
          f"{x5['publications']} publications cover this ratio, with relative capacity and scale interpolated linearly in the logarithm of the current ratio when needed: median relative capacity {x5['median_relative_capacity']:.2f}, median scale {x5['median_capacity_scale']:.2f}, scale below 0.90 in "
          f"{x5['scale_below_0.90']} cells, largest scale {x5['largest_scale']:.2f}. The balance 1 − s x can be written as (1 − s) + s (1 − x), as in the article, or as (1 − x) + x (1 − s); "
          f"the last row uses the second form, in which the cut-off term has a median share of {bl['share_cut_cut_first_q'][1]:.2f}. Using the last accepted cycle of each of the {cy['pearson_scale_vs_relative_capacity']['series']} "
          f"series, the Pearson correlation between s and the relative capacity is {cy['pearson_scale_vs_relative_capacity']['r']:.2f}.", cap=40)
    m = A9["modifier"]
    body = []
    for key, t in (("all", "All series that span at least 20 cycles"), ("shorter_than_100_cycles", "Shorter than 100 cycles"), ("100_cycles_or_more", "100 cycles or more"),
                   ("current_reported", "Current reported"), ("current_not_reported", "Current not reported"), ("three_or_more_later_cycles", "Three or more accepted later cycles"),
                   ("measured_capacity_all", "All series, measured capacity instead of s")):
        x = m[key]
        body.append((t, f"{x['series']} ({x['modified']})", f"{x['median_comparison']:.1f}", f"{x['median_modified']:.1f}".replace("-", "−"), pf(x["p_mixed_normal_scores"])))
    table("modifier_length", ["Series", "n (modified)", "Median loss, comparison group (% per 100 cycles)", "Median loss, modified (% per 100 cycles)", "p (mixed model)"], body,
          f"Losses are losses of the capacity scale in percent of s per 100 cycles, except in the last row. The mixed model uses normal scores computed within each subset and a random intercept per publication. "
          f"The interaction between modification and the logarithm of the length of the test has p = {pf(m['interaction_with_log_length_p'])}. "
          f"The rate of a series is the slope of 1 − s against the cycle number over the reference and the accepted later cycles: {m['series_with_one_later_cycle']} series have one later cycle "
          f"and {m['series_with_two_later_cycles']} have two.", cap=34)


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(HERE))
    corpus(); runs(); known(); funnel(); classes(); pairs(); registration(); stress(); fade(); flag_sensitivity(); review_checks()
    f4, f7 = FIGS.get("fig4", {}), FIGS.get("fig7", {}).get("example", {})
    src = [("Figure 4a", f4.get("cell", ""), f4.get("doi", "")),
           ("Figure 7a", f7.get("cell", ""), PAPERS.get("_".join(str(f7.get("cell", "")).split("_")[:-1]), {}).get("doi", ""))]
    src += [(f"Figure S3{'abcdef'[k]}", x["cell"], x["doi"]) for k, x in enumerate(FIGS.get("figS3", []))]
    companion("example_curve_sources", ["panel", "cell", "doi"], src)
