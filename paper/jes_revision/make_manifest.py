#!/usr/bin/env python
"""Manifest of the numbers quoted in the article, with a check against the text of the manuscript and of the SI.

    python paper/jes_revision/make_manifest.py                                   # manifest only
    python paper/jes_revision/make_manifest.py --manuscript MS.docx --si SI.docx  # manifest and check of the text

Each entry gives an identifier, the value read from a result file (file and key path), the document in which it is
quoted (manuscript or SI) and the string with which it must appear there.  A string contains the number with its
context (denominator, unit, interval), so that a number is never matched on its own.  Values derived from a result
file by a simple operation (a ratio, a count) are labelled with the operation.

The text of the article is not part of the repository.  When the two files are given (.docx through pandoc, or .md /
.txt), every string is searched in the text of its document after removal of the markup; missing strings are listed
and the exit code is 1.  Without the files the manifest is written and the check is skipped.  The script recomputes
nothing: it reads the frozen result files and writes results_manifest.json.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
R = HERE / "results"
SRC = {"a1": R / "a1_corpus_ratefits.json", "a2": R / "a2_registration.json", "a3": R / "a3_statistics.json", "a4": R / "a4_fv_tests.json",
       "a5": R / "a5_locked_test_set.json", "a6": R / "a6_unique_cell_checks.json", "a7": R / "a7_flag_sensitivity.json",
       "a8": R / "a8_method_comparison.json", "fig": HERE / "figures" / "figures.json",
       "explore": REPO / "report/explore/explore_spandb.json", "robust": REPO / "report/explore/robustness_cycles.json",
       "cycles": REPO / "report/cycles/cycles_v5_all.json", "fits": REPO / "report/spandb/analysis_v5_rt.csv"}
D = {k: json.loads(p.read_text(encoding="utf-8")) for k, p in SRC.items() if p.suffix == ".json"}
E = []


def get(src, path):
    v = D[src]
    for k in path:
        v = v[k]
    return v


def _entry(ident, src, key, value, text, fmt, scale, doc):
    if fmt is not None:
        shown = format(int(round(value * scale)) if fmt.endswith("d") else value * scale, fmt)
        if shown.replace("-", "−") not in text and shown not in text:
            raise SystemExit(f"{ident}: value {shown} is not part of the expected text {text!r}")
    E.append({"id": ident, "value": value, "source": str(SRC[src].relative_to(REPO)), "key": key, "document": doc, "text": text})


def add(ident, src, path, text, fmt=None, scale=1.0, doc="manuscript"):
    """text: string that must appear in the document; fmt: format with which the value is part of that string."""
    _entry(ident, src, "/".join(str(k) for k in path), get(src, path), text, fmt, scale, doc)


def addv(ident, src, operation, value, text, fmt=None, scale=1.0, doc="manuscript"):
    """Entry whose value is derived from a result file by a stated operation."""
    _entry(ident, src, operation, value, text, fmt, scale, doc)


def si(ident, src, path, text, fmt=None, scale=1.0):
    add(ident, src, path, text, fmt, scale, doc="si")


# ------------------------------------------------------------------------------------------------ manuscript
c = ["corpus"]
add("abstract.corpus", "a1", c + ["cells"], "2,933 cells from 297 publications, including 8,001 voltage–capacity curves from 935 cells", ",d")
add("abstract.eligible", "a1", ["rate_fits", "funnel_25mV", "all_criteria"], "Of 128 eligible cells, 54 met the criteria for model applicability", "d")
q = D["a1"]["rate_fits"]["loading"]["quartiles"]
addv("abstract.loading", "a1", "rate_fits/loading/quartiles: share of the lowest and highest group", q[0]["share"],
     "fell from 62% in the lowest sulfur loading group to 12% in the highest", ".0f", 100)
add("abstract.balance", "a2", ["balance", "series"], "Across 125 cycling series with at least 10% capacity loss, narrowing accounted for a median of 97%", "d")
k = D["fig"]["fig3"]["known_truth_rms"]
addv("abstract.recovery_fixed", "fig", "fig3/known_truth_rms/v4: U1 and U3", k["v4"]["U3"], "from 13–52 to 1.5–4.6 mV", ".0f")
addv("abstract.recovery_known", "fig", "fig3/known_truth_rms/v5_true: U1 and U3", k["v5_true"]["U3"], "from 13–52 to 1.5–4.6 mV", ".1f")
add("corpus.screened", "a1", c + ["screened"], "We initially screened 542 records and excluded 244 reviews and unrelated studies", "d")
add("corpus.relevance", "a1", c + ["relevance_counts", "A"], "106 reported curves at multiple currents, 175 at a single current and 17 reported only numerical values", "d")
add("corpus.records", "a1", c + ["status", "extracted"], "Of the remaining 298 records", "d")
add("corpus.publications", "a1", c + ["publications_with_cells"], "experimental results from 297 publications on Li–SPAN batteries", "d")
add("corpus.tests", "a1", c + ["tests"], "831 materials, 2,933 cell configurations and 5,424 electrochemical tests", ",d")
add("corpus.curves", "a1", c + ["curves"], "A total of 281 publications provided 8,001 curves from 935 cells, including 4,203 discharge and 3,798 charge curves", ",d")
add("corpus.methods", "a1", c + ["curves_by_extraction_method", "raster"], "10 curves directly from numerical data, 936 from vector graphics and 7,055 from published images", ",d")
add("corpus.flagged", "a1", c + ["curves_by_qc", "flagged"], "flagged 2,269 curves (28%) for potential inconsistencies, while 5,732 passed all checks", ",d")
t = c + ["temperature"]
add("corpus.with_points", "a1", t + ["curves_with_points"], "Of the 7,317 voltage–specific capacity curves containing at least ten points", ",d")
add("corpus.stated", "a1", t + ["stated_15_to_35"], "2,103 were measured between 15 and 35 °C and 4,666 had no reported temperature", ",d")
add("corpus.nominal", "a1", t + ["nominal_ambient_or_not_stated"], "We retained these 6,769 curves and excluded the remaining 548", ",d")
g = ["rate_fits", "geometry_reporting"]
add("rate.loading_reported", "a1", g + ["loading_reported"], "Sulfur loading was reported for 95 of the 128 cells and cathode thickness for 14 cells", "d")
add("rate.solver_data", "a1", ["rate_fits", "solver_vs_data_all_median_mV"], "against experimental data (17 mV)", ".0f")
f = ["funnel"]
add("reg.known_current", "a2", f + ["of_these_with_known_current"], "(324 of 551 candidate series)", "d")
add("surrogate.locked_mean", "a5", ["runs", "geo_v5_warm_s0", "mean_mV"], "the mean voltage error was 1.96 mV", ".2f")
pc = list(D["a5"]["runs"]["geo_v5_warm_s0"]["per_case"].values())
addv("surrogate.locked_above5", "a5", "runs/geo_v5_warm_s0/per_case: count > 5 mV", sum(v > 5 for v in pc), "Seven cases exceeded the individual target of 5 mV")
addv("surrogate.locked_cases", "a5", "runs/geo_v5_warm_s0/per_case: count", len(pc), "Across the 60 independent test cases", "d")
add("cells.theta_share", "a1", ["rate_fits", "transport_load", "share_le_0.006"], "84% of the eligible cells had a transport load at or below 0.006 A m⁻¹", ".0f", 100)
zr = D["fig"]["fig3"]["Z_rms_relative_to_true"]
addv("known.Z_loading", "fig", "fig3/known_truth_rms/v5_load/Z divided by the true resistance (20 Ω cm²)", zr["v5_load"],
     "the RMS error in resistance was 29% of its true value", ".0f", 100)
addv("known.Z_true", "fig", "fig3/known_truth_rms/v5_true/Z divided by the true resistance (20 Ω cm²)", zr["v5_true"], "reduced this error to 11%", ".0f", 100)
add("known.cells", "fig", ["fig3", "known_truth_cells"], "We simulated 20 cells with the finite-volume solver", "d")
rf = ["rate_fits"]
add("rate.eligible", "a1", rf + ["eligible", "publications"], "54 of the 128 eligible cells from 69 publications", "d")
add("rate.passed", "a1", rf + ["funnel_25mV", "interpolation_passed"], "Of the 54 cells that met all applicable criteria, 33 also passed the interpolation test", "d")
add("rate.calibration_only", "a1", rf + ["funnel_25mV", "calibration_only"], "The remaining 21 lacked a usable intermediate current", "d")
st = D["a1"]["rate_fits"]
addv("rate.share_88", "a1", "rate_fits/funnel_25mV/interpolation_passed / structure/with_scored_in_between_prediction",
     st["funnel_25mV"]["interpolation_passed"] / st["structure"]["with_scored_in_between_prediction"],
     "Among the 88 cells for which interpolation could be evaluated, 37.5% met all criteria", ".1f", 100)
add("rate.interp_median", "a1", rf + ["in_between_predictions", "median_mV"], "increased from 25 mV for interpolation to 37 mV for extrapolation", ".0f")
add("rate.extrap_median", "a1", rf + ["extrapolated_predictions", "median_mV"], "increased from 25 mV for interpolation to 37 mV for extrapolation", ".0f")
add("rate.counts", "a1", rf + ["in_between_predictions", "n"], "calibration (128 cells), interpolation (155 predictions) and extrapolation (56 predictions)", "d")
addv("rate.loading_low", "a1", "rate_fits/loading/quartiles[0]/share", q[0]["share"], "from approximately 62% in the lowest loading group to 12% in the highest", ".0f", 100)
addv("rate.loading_high", "a1", "rate_fits/loading/quartiles[3]/share", q[3]["share"], "from approximately 62% in the lowest loading group to 12% in the highest", ".0f", 100)
add("rate.loading_p", "a1", rf + ["loading", "gee_all_complete_cases", "p"], "after accounting for differences among publications (p = 0.001)", ".3f")
add("rate.loading_n", "a1", rf + ["loading", "n"], "for the 95 cells with reported sulfur loading", "d")
add("rate.registration_s", "explore", ["rate_tests_model_free", "cells_with_stretch_below_0p9_at_5x"], "44% of the experimental cells showed a contraction of more than 10%", ".0f", 100)
with open(SRC["fits"], newline="", encoding="utf-8") as fh:
    us = sorted(float(r["util_S"]) for r in csv.DictReader(fh)
                if r["described"] == "True" and r["room_temperature"] == "True" and r["anode_reference"] == "Li" and r["util_S"] not in ("", "nan"))
addv("rate.u_median", "fits", f"median of util_S over the {len(us)} cells that meet all criteria and have a capacity per gram of sulfur",
     (us[(len(us) - 1) // 2] + us[len(us) // 2]) / 2, "the median value of u was 1.28", ".2f")
addv("rate.u_cells", "fits", "cells that meet all criteria with util_S", len(us), "The median scale factor is 1.28 for the 43 cells", "d", doc="si")
z = ["fitted_Z_vs_charge_branch_slope"]
add("z.all", "a6", z + ["all_fitted", "spearman"], "from 0.58 across all eligible cells with charge data to 0.79 among those meeting all applicability criteria", ".2f")
add("z.des", "a6", z + ["all_criteria", "spearman"], "from 0.58 across all eligible cells with charge data to 0.79 among those meeting all applicability criteria", ".2f")
add("z.des_n", "a6", z + ["all_criteria", "cells"], "for 27 cells meeting all applicability criteria", "d")
add("z.ratio", "a6", z + ["all_criteria", "Z_over_slope_q", 1], "the median ratio of Z to the slope was 0.59", ".2f")
add("pairs.n", "a3", ["z_pairs", "pairs"], "We identified 16 pairs of cells", "d")
add("pairs.significant", "a3", ["z_pairs", "abs_z_above_2"], "In 13 pairs, the difference in fitted resistance exceeded twice its estimated standard deviation", "d")
add("pairs.charge_n", "a3", ["z_pairs", "with_charge_slope"], "Charge curves were available for ten pairs from six publications")
add("pairs.charge_pubs", "a3", ["z_pairs", "publications_with_charge_slope"], "Charge curves were available for ten pairs from six publications")
add("pairs.charge", "a3", ["z_pairs", "same_sign_as_charge_slope"], "In nine of these pairs")
sc = ["sulfur_content"]
add("sulfur.cells", "a3", sc + ["cells"], "the analysis included 246 cells from 113 publications", "d")
add("sulfur.between", "a3", sc + ["between_publication", "slope_mV_per_wt"], "increased by approximately 4.2 mV per percentage point of sulfur content", ".1f")
u1 = ["fig5b_class_effects", "U0_1_mV"]
add("u1.ether", "a7", u1 + ["all", "effects_vs_carbonate", "ether (dilute)", 0], "The estimated difference was 47 mV in the full comparison", ".0f")
ex = D["fig"]["fig7"]["example"]
addv("reg.example_s", "fig", "fig7/example/s", ex["s"], "by s = 0.754 and decreasing its voltage by 64 mV", ".3f")
addv("reg.example_delta", "fig", "fig7/example/delta_mV", ex["delta_mV"], "by s = 0.754 and decreasing its voltage by 64 mV", ".0f")
addv("reg.example_contraction", "fig", "1 - fig7/example/s", 1 - ex["s"], "by approximately 25% and lowering its voltage by 64 mV", ".0f", 100)
add("cyc.model_series", "cycles", ["summary", "usable_series"], "a later discharge in 47 series", "d")
add("reg.accepted", "a2", f + ["later_cycles_accepted"], "575 later cycles in 273 series from 128 publications, with a median voltage error of 7 mV", "d")
add("reg.accepted_series", "a2", f + ["usable"], "575 later cycles in 273 series from 128 publications, with a median voltage error of 7 mV", "d")
add("reg.cv", "a2", ["identifiability", "cv_rms_mV_q", "both", 1], "13 mV with both parameters, compared with 21 mV for a voltage shift alone and 56 mV for a change in capacity scale alone", ".0f")
m8 = ["all_with_a_registration_result"]
add("reg.parity_n", "a8", m8 + ["later_cycles"], "for the 116 later cycles that both could describe", "d")
add("reg.parity_cells", "a8", m8 + ["cells"], "for 116 later cycles from 45 cells", "d")
add("reg.parity_s", "a8", m8 + ["capacity_scale", "pearson"], "0.95 for the capacity scale and 0.98 for the voltage shift", ".2f")
add("reg.parity_dV", "a8", m8 + ["voltage_shift_mV", "pearson"], "0.95 for the capacity scale and 0.98 for the voltage shift", ".2f")
b = ["balance"]
add("bal.series", "a2", b + ["series"], "Across 125 cycling series from 74 publications with at least 10% capacity fade", "d")
add("bal.share", "a2", ["base", "fade10", "share_scale_q", 1], "accounted for a median of 97% of the observed capacity loss", ".0f", 100)
add("bal.above1", "a2", b + ["share_above_1"], "In 43 series, the estimated contraction exceeded the measured capacity loss", "d")
ag = b + ["aggregations_of_the_share"]
add("bal.with_current", "a2", ag + ["series_with_recorded_current", "median"], "yielded the same rounded median of 97%", ".0f", 100)
add("bal.pub_weighted", "a2", ag + ["publication_weighted", "median"], "yielded the same rounded median of 97%", ".0f", 100)
br = ["charge_curves", "cycling", "after_cycle_10"]
add("branch.cycles", "explore", br + ["later_cycles"], "Across 483 later cycles with both charge and discharge curves", "d")
add("branch.dis", "explore", br + ["median_discharge_voltage_loss_mV"], "the median discharge voltage decreased by 44 mV and the median charge voltage increased by 64 mV", ".0f")
add("branch.chg", "explore", br + ["median_charge_voltage_rise_mV"], "the median discharge voltage decreased by 44 mV and the median charge voltage increased by 64 mV", ".0f")
bo = D["explore"]["charge_curves"]["cycling"]["after_cycle_10"]
addv("branch.opposite", "explore", "charge_curves/cycling/after_cycle_10: charge_moves_opposite_ie_polarization / changes of at least 20 mV",
     bo["charge_moves_opposite_ie_polarization"] / D["fig"]["fig8"]["cycles_with_discharge_change_of_20mV"], "moved in opposite directions in 90% of cases", ".0f", 100)
fd = ["fade"]
add("fade.series", "a3", fd + ["series"], "We compared 263 cycling series from 124 publications", "d")
add("fade.median", "explore", ["capacity_fade", "rates_per_100_cycles", "active_material_loss_q25_med_q75", 1], "The median loss of capacity scale was 6.3% per 100 cycles", ".1f")
add("fade.negative", "a3", fd + ["axis_range_fig8", "negative"], "In 54 series, the capacity scale increased", "d")
add("fade.modified", "a3", fd + ["modified_vs_rest", "median", 0], "was 2.5% per 100 cycles for cells with a reported modifier and 7.9% for the combined comparison group", ".1f")
add("fade.rest", "a3", fd + ["modified_vs_rest", "median", 1], "was 2.5% per 100 cycles for cells with a reported modifier and 7.9% for the combined comparison group", ".1f")
qd = next(x for x in D["a3"]["screen_48_tests"] if x["outcome"] == "s_loss_100" and x["predictor"] == "doped")
addv("fade.modified_q", "a3", "screen_48_tests: outcome s_loss_100, predictor doped, q_BH", qd["q_BH"], "q = 0.018 for modification", ".3f")
h50 = fd + ["common_horizon", "50", "modified", "median"]
add("fade.h50_modified", "a3", h50 + [0], "the median loss was 0.7% for modified SPAN and 3.1% for the comparison group", ".1f")
add("fade.h50_rest", "a3", h50 + [1], "the median loss was 0.7% for modified SPAN and 3.1% for the comparison group", ".1f")
pm = ["pairs_modified"]
add("fade.pairs", "a3", pm + ["pairs"], "We identified 14 pairs of cells tested in the same reported electrolyte", "d")
add("fade.pairs_positive", "a3", pm + ["pairs_modified_higher_scale"], "the modified material retained a larger capacity scale in 12 pairs", "d")
add("fade.pairs_pub", "a3", pm + ["publication_medians_positive_scale"], "in all 11 publications, with a median advantage of 7.6 percentage points", "d")
add("fade.pairs_median", "a3", pm + ["median_over_publications_scale_points"], "in all 11 publications, with a median advantage of 7.6 percentage points", ".1f")
add("fade.pairs_explicit", "a3", pm + ["explicit_controls_only", "publication_medians_positive_scale"], "remained positive in all seven remaining publications")
add("fade.known_class", "a3", fd + ["carbonate_vs_other", "mixed_normal_scores", "n"], "Among the 260 series with a reported electrolyte", "d")
add("fade.carbonate", "a3", fd + ["carbonate_vs_other_liquids", "median", 0], "similar median losses of 5.2% and 5.4% per 100 cycles", ".1f")
add("fade.liquids", "a3", fd + ["carbonate_vs_other_liquids", "median", 1], "similar median losses of 5.2% and 5.4% per 100 cycles", ".1f")
add("fade.subset", "robust", ["network_series", "n_series"], "in the 42 cycling series that the continuum model could describe", "d")
add("first.cells", "a6", ["first_cycle", "cells_with_ratio"], "Across 315 cells from 152 publications", "d")
add("first.ratio", "a6", ["first_cycle", "ratio_q", 1], "between cycles 2 and 5 was 1.32", ".2f")
add("first.share", "a3", ["first_cycle", "reported_per_g_sulfur_only", "share_above_1675"], "65% exceeded the theoretical capacity of elemental sulfur", ".0f", 100)
add("early.remainder", "explore", ["capacity_fade", "first_cycles", "capacity_balance_residual_q25_med_q75", 1],
    "decreased in magnitude from 10% of the reference capacity to nearly zero", ".0f", -100)
add("hyst.cells", "a6", ["unique_cells"], "Across 96 cells, the median difference between the mean charge and discharge voltages was 0.37 V", "d")
add("hyst.gap", "a6", ["gap_slowest_current_V_q", 1], "Across 96 cells, the median difference between the mean charge and discharge voltages was 0.37 V", ".2f")
add("hyst.intercept", "a6", ["gap_zero_current_V_q", 1], "linear extrapolation to zero current gave a median intercept of 0.32 V", ".2f")
add("conclusions.curves", "a1", c + ["publications_with_curves"], "8,001 voltage profiles from 281 publications", "d")
add("conclusions.cells", "a1", rf + ["funnel_25mV", "all_criteria"], "Among the 128 eligible cells from the literature, 54 met the applicable model criteria, including 33", "d")

# ------------------------------------------------------------------------------------------------ Supporting Information
si("si.locked_row", "a5", ["runs", "geo_v5_warm_s0", "max_mV"], "1.96 (0.53; 17.7)", ".1f")
si("si.grid_theta", "a4", ["convergence", 2, "theta_A_m"], "0.015 versus 0.024 A m⁻¹", ".3f")
si("si.rate_eligible", "a1", rf + ["eligible", "n"], "128 (69)", "d")
si("si.rate_structure", "a1", rf + ["structure", "with_scored_in_between_prediction"], "88 / 11 / 29", "d")
si("si.rate_all", "a1", rf + ["funnel_25mV", "all_criteria"], "54 (36)", "d")
si("si.rate_not_described", "a1", rf + ["calibration_compatible_not_described", "in_between_prediction_above_25"],
   "32 fail an interpolated prediction, 13 the solver check and 4 the bound on u", "d")
si("si.solver_data_described", "a1", rf + ["described", "median_solver_vs_data_mV"], "the median misfit of the solver against the data is 14 mV", ".0f")
si("si.fit_time", "a1", rf + ["fit_wall_time_s", "median"], "took a median of 79 s (quartiles 68–92 s)", ".0f")
si("si.loading_or", "a1", rf + ["loading", "gee_all_complete_cases", "odds_ratio_per_e_fold"], "was 0.32 (95% CI 0.16–0.64, p = 0.0014)", ".2f")
si("si.loading_or_cal", "a1", rf + ["loading", "gee_outcome_calibration_within_25", "odds_ratio_per_e_fold"], "it was 0.27 (0.10–0.74, p = 0.011)", ".2f")
si("si.reg_series", "a2", f + ["series_built"], "Series remaining after the capacity filter (one series removed) | 331", "d")
si("si.reg_evaluated", "a2", f + ["later_cycles_attempted"], "Later cycles evaluated | 751", "d")
si("si.reg_rejected", "a2", f + ["later_cycles_rejected"], "Later cycles rejected across retained series | 176", "d")
si("si.reg_accepted", "a2", f + ["usable"], "273 (253; 128)", "d")
si("si.bal_share", "a2", ["base", "fade10", "share_scale_q", 1], "0.968 (0.846 to 1.038); interval of the median 0.928 to 0.990", ".3f")
si("si.bal_sum", "a2", b + ["sum_ratio_scale"], "0.92 and 0.096", ".2f")
si("si.bal_current", "a2", ag + ["series_with_recorded_current", "median"], "0.970 (94; 54)", ".3f")
si("si.bal_pub", "a2", ag + ["publication_weighted", "median"], "0.974 (74)", ".3f")
si("si.bal_remainder", "a2", b + ["abs_r_bal_above_0.05"], "Series with an absolute balance remainder above 0.05 | 7", "d")
si("si.ident_p95", "a2", ["identifiability", "abs_diff_p95"], "95th percentile | 0.025", ".3f")
si("si.ident_signal", "a2", ["identifiability", "signal_5pct_mV_q", 1], "15.5 mV (11.9–19.9)", ".1f")
si("si.flag_z", "a7", ["fig4a_resistance_vs_charge_branch", "all_criteria", "without_poorly_identified_or_box_edge", "spearman"], "0.77 (0.48–0.94)", ".2f")
si("si.flag_u1", "a7", u1 + ["without_poorly_identified_or_box_edge", "effects_vs_carbonate", "ether (dilute)", 0], "+30 (+3 to +58); p = 0.032", ".0f")
si("si.flag_u1_strict", "a7", u1 + ["without_any_flag_except_misfit", "effects_vs_carbonate", "ether (dilute)", 0], "+21 (−33 to +76); p = 0.44", ".0f")
si("si.flag_cells", "a7", ["cells_by_selection", "without_poorly_identified_or_box_edge"],
   "Among 54 qualifying cells, 32 had neither a poorly identified parameter nor a parameter at a bound. Twenty passed the stricter screen", "d")
si("si.z_ratio", "a6", z + ["all_criteria", "Z_over_slope_q", 1], "0.59 (0.40–0.78)", ".2f")
si("si.sulfur_within", "a3", sc + ["within_publication", "slope_mV_per_wt"], "+3.0 (−0.6 to +6.6); p = 0.10", ".1f")
si("si.sulfur_positive", "a3", sc + ["per_publication_slopes", "positive"], "12 of 24 positive", "d")
si("si.contrast_modified", "a3", fd + ["modified_vs_rest", "difference_of_medians"], "−5.4 (−7.8 to −2.1) | 0.0015 | 0.0055 | 0.016", ".1f")
si("si.contrast_carbonate", "a3", fd + ["carbonate_vs_other", "difference_of_medians"], "−1.5 (−5.9 to +3.3) | 0.87 | 0.38 | 0.70", ".1f")
si("si.pairs_explicit", "a3", pm + ["explicit_controls_only", "median_over_publications_scale_points"],
   "all seven publication medians were positive (8.9 points, p = 0.016)", ".1f")
si("si.subset", "robust", ["network_series", "active_sulfur_loss_per_100", "median_carbonate"],
   "carbonate cells lost 1.0% and the others 5.4% of the scale factor per 100 cycles", ".1f")
si("si.first_valid", "a3", ["first_cycle", "reported_per_g_sulfur_only", "above_1675"], "Above 1,675 mAh gS⁻¹ in 71 of 109 cases (65%)", "d")
si("si.first_all", "a3", ["first_cycle", "with_q1_per_gS"], "73% above 1,675 (207)", "d")
m9 = ["restricted_sample"]
si("si.parity_n", "a8", m9 + ["later_cycles"], "left 110 discharges from 44 cells", "d")
si("si.parity_s", "a8", m9 + ["capacity_scale", "pearson"], "0.94 for the capacity scale and 0.98 for the voltage shift", ".2f")
si("si.parity_excluded", "a8", ["exclusions", "registration_misfit_above_25mV"], "four had a registration error above 25 mV")
si("si.early", "explore", ["capacity_fade", "first_cycles", "capacity_balance_residual_q25_med_q75", 1], "the remainder of the balance is −0.10 (−0.13 to −0.05)", ".2f")


def text_of(path):
    """Plain text of a document: .docx through pandoc, .md or .txt as stored; markup and repeated spaces removed."""
    path = Path(path)
    raw = (subprocess.run(["pandoc", "-f", "docx", "-t", "gfm", "--wrap=none", str(path)], check=True, capture_output=True, text=True, encoding="utf-8").stdout
           if path.suffix.lower() == ".docx" else path.read_text(encoding="utf-8"))
    t = re.sub(r"\\([\[\]<>*_#|~$^'\"-])", r"\1", raw)
    t = re.sub(r"</?su[bp]>", "", t).replace("*", "").replace("`", "").replace("$", "")
    return re.sub(r"\s+", " ", t)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--manuscript", default=None, help="manuscript (.docx, .md or .txt)")
    ap.add_argument("--si", default=None, help="Supporting Information (.docx, .md or .txt)")
    a = ap.parse_args()
    docs, checked = {}, {}
    for name, path in (("manuscript", a.manuscript), ("si", a.si)):
        if path:
            docs[name] = text_of(path)
            checked[name] = {"file": re.sub(r"^[0-9a-f]{8}-", "", Path(path).name), "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
    missing = [(e["id"], e["document"], e["text"]) for e in E if e["document"] in docs and re.sub(r"\s+", " ", e["text"]) not in docs[e["document"]]]
    out = HERE / "results_manifest.json"
    new = json.loads(json.dumps(E, default=float))
    n = {d: sum(e["document"] == d for e in E) for d in ("manuscript", "si")}
    print(f"{len(E)} entries ({n['manuscript']} manuscript, {n['si']} Supporting Information)")
    if not docs:
        stored = json.loads(out.read_text(encoding="utf-8")) if out.exists() else {}
        if stored.get("entries") == new:
            print("no text given: entries equal to the stored manifest, which keeps its record of the check of the text")
            return 0
        out.write_text(json.dumps({"entries": new, "checked_against": None, "missing": []}, indent=1, ensure_ascii=False) + "\n",
                       encoding="utf-8", newline="\n")
        print("no text given: manifest written, check of the text skipped")
        return 0
    out.write_text(json.dumps({"entries": new, "checked_against": checked, "missing": [list(m) for m in missing]}, indent=1, ensure_ascii=False) + "\n",
                   encoding="utf-8", newline="\n")
    print(f"checked against {', '.join(v['file'] for v in checked.values())}: {len(missing)} strings not found")
    for i, d, t in missing:
        print("  MISSING", i, f"[{d}]", "|", t)
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
