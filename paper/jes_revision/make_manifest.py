#!/usr/bin/env python
"""Machine-readable manifest of the headline numbers of the JES revision, with a check against the text.

    python paper/jes_revision/make_manifest.py

Each entry gives an identifier, the value read from a result file (file and key path), the strings with which the
value must appear in manuscript.md, and the section of the manuscript in which each string is found.  An expected string
contains the number with its context (denominator, unit, interval), so that a number is never matched on its own.
Values derived from a result file by a simple operation (a ratio, a count over the cases of a table) are labelled with
the operation.  The script recomputes nothing: it reads the frozen result files, writes results_manifest.json and
reports every entry whose string is missing from the manuscript (exit code 1).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
R = HERE / "results"
SRC = {"a1": R / "a1_corpus_ratefits.json", "a2": R / "a2_registration.json", "a3": R / "a3_statistics.json", "a4": R / "a4_fv_tests.json",
       "a5": R / "a5_locked_test_set.json", "a6": R / "a6_unique_cell_checks.json", "fig": HERE / "figures" / "figures.json",
       "explore": REPO / "report/explore/explore_spandb.json", "robust": REPO / "report/explore/robustness_cycles.json",
       "cycles": REPO / "report/cycles/cycles_v5_all.json", "deck": REPO / "report/findings_deck/numbers.json",
       "a7": R / "a7_flag_sensitivity.json"}
D = {k: json.loads(p.read_text()) for k, p in SRC.items()}


def get(src, path):
    v = D[src]
    for k in path:
        v = v[k]
    return v


E = []


def add(ident, src, path, text, fmt=None, scale=1.0):
    """text: string(s) that must appear in the manuscript; fmt: format of the value used to build the expected string."""
    v = get(src, path)
    exp = [text] if isinstance(text, str) else list(text)
    if fmt is not None:
        shown = format(int(round(v * scale)) if fmt.endswith('d') else v * scale, fmt)
        if not any(shown.replace("-", "−") in t or shown in t for t in exp):
            raise SystemExit(f"{ident}: value {shown} is not part of the expected text {exp}")
    E.append({"id": ident, "value": v, "source": str(SRC[src].relative_to(REPO)), "key": "/".join(str(k) for k in path), "text": exp})


def addv(ident, src, operation, value, text, fmt=None, scale=1.0):
    """Entry whose value is derived from a result file by a stated operation."""
    exp = [text] if isinstance(text, str) else list(text)
    if fmt is not None:
        shown = format(int(round(value * scale)) if fmt.endswith('d') else value * scale, fmt)
        if not any(shown.replace("-", "−") in t or shown in t for t in exp):
            raise SystemExit(f"{ident}: value {shown} is not part of the expected text {exp}")
    E.append({"id": ident, "value": value, "source": str(SRC[src].relative_to(REPO)), "key": operation, "text": exp})


# corpus
add("corpus.screened", "a1", ["corpus", "screened"], "542 records on SPAN cathodes", "d")
add("corpus.publications", "a1", ["corpus", "publications_with_cells"], "5,424 tests from 297 publications (Fig. 1a)", "d")
add("corpus.cells", "a1", ["corpus", "cells"], "831 materials, 2,933 cells and 5,424 tests", ",d")
add("corpus.curves", "a1", ["corpus", "curves"], "provided 8,001 curves from 935 cells (4,203 discharge and 3,798 charge)", ",d")
add("corpus.pub_curves", "a1", ["corpus", "publications_with_curves"], "281 publications provided 8,001 curves from 935 cells", "d")
add("corpus.cells_curves", "a1", ["corpus", "reporting_cells_with_curves", "cells"], "281 publications provided 8,001 curves from 935 cells", "d")
add("corpus.flagged", "a1", ["corpus", "curves_by_qc", "flagged"], "flagged 2,269 curves (28%)", ",d")
add("corpus.with_points", "a1", ["corpus", "temperature", "curves_with_points"], "Of 7,317 voltage–specific capacity curves", ",d")
t = D["a1"]["corpus"]["temperature"]
addv("corpus.stated_T_share", "a1", "corpus/temperature/stated_temperature / curves_with_points", t["stated_temperature"] / t["curves_with_points"],
     "a test temperature is stated for 36% of the curves", ".0f", 100)
add("corpus.nominal", "a1", ["corpus", "temperature", "nominal_ambient_or_not_stated"], "We retained these 6,769 curves", ",d")
# surrogate
add("surrogate.selection_mean", "fig", ["fig2", "selection_mean"], "0.65 mV on the 24 checkpoint-selection cases", ".2f")
add("surrogate.validation_mean", "fig", ["fig2", "validation_mean"], "4.5 mV on the 72 validation cases", ".1f")
add("surrogate.validation_max", "fig", ["fig2", "validation_max"], "(maximum 21.8 mV)", ".1f")
add("surrogate.locked_mean", "a5", ["runs", "geo_v5_warm_s0", "mean_mV"], "the mean was 1.96 mV", ".2f")
add("surrogate.locked_median", "a5", ["runs", "geo_v5_warm_s0", "median_mV"], "the median 0.5 mV", ".1f")
add("surrogate.locked_max", "a5", ["runs", "geo_v5_warm_s0", "max_mV"], "the maximum 17.7 mV", ".1f")
pc = list(D["a5"]["runs"]["geo_v5_warm_s0"]["per_case"].values())
addv("surrogate.locked_below2", "a5", "runs/geo_v5_warm_s0/per_case: count < 2 mV", sum(v < 2 for v in pc), "Errors fell below 2 mV in 49 cases", "d")
addv("surrogate.locked_above5", "a5", "runs/geo_v5_warm_s0/per_case: count > 5 mV", sum(v > 5 for v in pc), "Seven exceeded 5 mV, all at a transport load above 0.007 A m⁻¹")
add("surrogate.mesh_theta", "a4", ["convergence", 2, "theta_A_m"], "at the highest transport load tested, 0.024 A m⁻¹", ".3f")
add("cells.theta_median", "a1", ["rate_fits", "transport_load", "median"], "median transport load of 0.0023 A m⁻¹", ".4f")
add("cells.theta_share", "a1", ["rate_fits", "transport_load", "share_le_0.006"], "a threshold below which 84% of cells fell", ".0f", 100)
for k, t_, f in (("U1", "potentials are 1.5, 2.0 and 4.6 mV", ".1f"), ("U3", "potentials are 1.5, 2.0 and 4.6 mV", ".1f"),
                 ("k1", "the error of the rate constant is 3.7%", ".1f"), ("Z", "that of the resistance is 2.2 Ω cm²", ".1f")):
    add(f"known.true.{k}", "fig", ["fig2", "known_truth_rms", "v5_true", k], t_, f)
for k, t_, f in (("U1", "gives 12.7, 16.0 and 51.7 mV, 74% and 13.5 Ω cm²", ".1f"), ("U3", "gives 12.7, 16.0 and 51.7 mV, 74% and 13.5 Ω cm²", ".1f"),
                 ("k1", "gives 12.7, 16.0 and 51.7 mV, 74% and 13.5 Ω cm²", ".0f"), ("Z", "gives 12.7, 16.0 and 51.7 mV, 74% and 13.5 Ω cm²", ".1f")):
    add(f"known.fixed.{k}", "fig", ["fig2", "known_truth_rms", "v4", k], t_, f)
for k, t_, f in (("U1", "the errors are 3.3, 1.9 and 5.2 mV, 6.7% and 5.8 Ω cm²", ".1f"), ("k1", "the errors are 3.3, 1.9 and 5.2 mV, 6.7% and 5.8 Ω cm²", ".1f"),
                 ("Z", "the errors are 3.3, 1.9 and 5.2 mV, 6.7% and 5.8 Ω cm²", ".1f")):
    add(f"known.loading.{k}", "fig", ["fig2", "known_truth_rms", "v5_load", k], t_, f)
# rate fits
rf = ["rate_fits"]
add("rate.cells", "a1", rf + ["cells_with_two_or_more_currents"], "171 cells", "d")
add("rate.fitted", "a1", rf + ["fitted_all"], "For 141 of them", "d")
add("rate.eligible", "a1", rf + ["eligible", "n"], "128 eligible cells from 69 publications", "d")
add("rate.two_currents", "a1", rf + ["structure", "exactly_two_usable_currents"], "23 cells have exactly two usable currents", "d")
add("rate.with_interp", "a1", rf + ["structure", "with_scored_in_between_prediction"], "88 cells have at least one scored interpolated prediction", "d")
add("rate.calibration", "a1", rf + ["funnel_25mV", "calibration_within"], "94 met the 25 mV calibration threshold", "d")
add("rate.solver", "a1", rf + ["funnel_25mV", "and_solver_check"], "81 also passed the solver check", "d")
add("rate.scale", "a1", rf + ["funnel_25mV", "and_scale_factor"], "78 satisfied the bound on u", "d")
add("rate.tested", "a1", rf + ["funnel_25mV", "interpolation_tested"], "57 had intermediate currents available for testing", "d")
add("rate.passed", "a1", rf + ["funnel_25mV", "interpolation_passed"], "57 had intermediate currents available for testing and 33 passed", "d")
add("rate.calibration_only", "a1", rf + ["funnel_25mV", "calibration_only"], "the remaining 21 had only calibration data", "d")
add("rate.all", "a1", rf + ["funnel_25mV", "all_criteria"], "54 cells from 36 publications", "d")
st = D["a1"]["rate_fits"]
addv("rate.share_88", "a1", "rate_fits/funnel_25mV/interpolation_passed / structure/with_scored_in_between_prediction",
     st["funnel_25mV"]["interpolation_passed"] / st["structure"]["with_scored_in_between_prediction"], "33 of them met all criteria (37.5%)", ".1f", 100)
add("rate.interp_n", "a1", rf + ["in_between_predictions", "n"], "25 mV for 155 interpolations", "d")
add("rate.interp_median", "a1", rf + ["in_between_predictions", "median_mV"], "median errors were 25 mV for 155 interpolations", ".0f")
add("rate.extrap_median", "a1", rf + ["extrapolated_predictions", "median_mV"], "37 mV for 56 extrapolations", ".0f")
add("rate.thresholds", "a1", rf + ["threshold_sensitivity", "50", "all_criteria"], "12, 54, 67 and 76 cells met the criteria", "d")
add("rate.example_fit", "fig", ["fig3", "fit_mV"], "errors of 13 mV in calibration", ".0f")
add("rate.example_interp", "fig", ["fig3", "interpolation"], "20 mV in interpolation", ".0f")
add("rate.example_extrap", "fig", ["fig3", "extrapolation"], "87 mV at twice the highest fitted current", ".0f")
add("rate.loading_or", "a1", rf + ["loading", "gee_all_complete_cases", "odds_ratio_per_e_fold"], "odds ratio of 0.32 per e-fold of loading (0.16–0.64, p = 0.001; 56 publications)", ".2f")
add("rate.loading_or_cal", "a1", rf + ["loading", "gee_outcome_calibration_within_25", "odds_ratio_per_e_fold"], "odds ratio 0.27, 0.10–0.74", ".2f")
add("rate.registration_cells", "explore", ["rate_tests_model_free", "cells"], "115 cells from 62 publications", "d")
add("rate.registration_s", "explore", ["rate_tests_model_free", "cells_with_stretch_below_0p9_at_5x"], "In 44% of the cells", ".0f", 100)
# effective descriptors
z = ["fitted_Z_vs_charge_branch_slope"]
add("z.all", "a6", z + ["all_fitted", "spearman"], "0.58 for all eligible cells with charge curves (55 cells, 33 publications)", ".2f")
add("z.cal", "a6", z + ["calibration_compatible", "spearman"], "0.71 for the calibration-compatible cells (45 cells)", ".2f")
add("z.des", "a6", z + ["all_criteria", "spearman"], "0.79 for the cells that meet all criteria (27 cells, 19 publications; interval from resampling publications 0.59–0.92)", ".2f")
fs = ["fig4a_resistance_vs_charge_branch", "all_criteria"]
add("z.des_noflag", "a7", fs + ["without_poorly_identified_or_box_edge", "spearman"], "remains 0.77 (0.48–0.94; 23 cells)", ".2f")
add("z.des_unflagged", "a7", fs + ["without_any_flag_except_misfit", "spearman"], "0.76 (0.39–0.94) for the 16 cells without any flag", ".2f")
add("z.ratio", "a6", z + ["all_criteria", "Z_over_slope_q", 1], "median ratio of 0.59", ".2f")
add("z.k", "explore", ["caveats_of_fitted_parameters", "Z_vs_k0_1", "spearman"], "rank correlation 0.58", ".2f")
add("z.eis", "explore", ["caveats_of_fitted_parameters", "reported_EIS_vs_fitted_Z", "spearman"], "rank correlation 0.26, p = 0.33", ".2f")
add("pairs.n", "a3", ["z_pairs", "pairs"], "Sixteen such pairs")
add("pairs.significant", "a3", ["z_pairs", "abs_z_above_2"], "In 13 pairs", "d")
add("pairs.charge", "a3", ["z_pairs", "same_sign_as_charge_slope"], "in nine (rank correlation 0.70, p = 0.025)")
pb = ["fig4b_electrolyte_pairs", "without_poorly_identified_or_box_edge"]
add("pairs.noflag", "a7", pb + ["pairs"], "In the seven pairs in which neither cell is flagged")
add("pairs.noflag_sig", "a7", pb + ["abs_z_above_2"], "six differences exceed two standard deviations and the charge branch has the same sign in five of six")
add("u1.ether", "deck", ["class_effects", "U0_1_mV:ether (dilute)", 0], "47 mV higher in dilute ether electrolytes than in carbonate electrolytes (14–80 mV, p = 0.005", ".0f")
ue = ["fig5b_class_effects", "U0_1_mV"]
add("u1.ether_noflag", "a7", ue + ["without_poorly_identified_or_box_edge", "effects_vs_carbonate", "ether (dilute)", 0], "(30 mV, 3–58 mV, p = 0.03; 29 cells)", ".0f")
add("u1.ether_unflagged", "a7", ue + ["without_any_flag_except_misfit", "effects_vs_carbonate", "ether (dilute)", 0], "among the 15 cells without any flag (21 mV, −33 to 76 mV", ".0f")
sc = ["sulfur_content"]
add("sulfur.random", "a3", sc + ["random_intercept", "slope_mV_per_wt"], "3.9 mV per wt % sulfur in a random-intercept model (2.2–5.6", ".1f")
add("sulfur.random_n", "a3", sc + ["cells"], "Across 246 cells from 113 publications", "d")
add("sulfur.between", "a3", sc + ["between_publication", "slope_mV_per_wt"], "a slope between publications of 4.2 mV per wt % (2.2–6.1)", ".1f")
add("sulfur.within", "a3", sc + ["within_publication", "slope_mV_per_wt"], "3.0 mV per wt %, whose interval includes zero (−0.6 to 6.6, p = 0.10; 72 cells in 26 publications)", ".1f")
add("sulfur.positive", "a3", sc + ["per_publication_slopes", "positive"], "Only 12 of the 24 publications", "d")
# cycling
add("cyc.pinn_series", "cycles", ["summary", "n_series"], "Of 86 such series (77 cells, 47 publications)", "d")
add("cyc.pinn_usable", "cycles", ["summary", "usable_series"], "47 series from 45 cells", "d")
f = ["funnel"]
add("reg.known_current", "a2", f + ["of_these_with_known_current"], "(324 of 551 candidate series)", "d")
add("reg.two_cycles", "a2", f + ["with_two_or_more_cycles"], "Of 551 series with two or more cycles", "d")
add("reg.ref10", "a2", f + ["with_reference_at_cycle_10_or_later_and_a_later_cycle"], "332 have a reference at cycle 10 or later", "d")
add("reg.accepted", "a2", f + ["usable"], "273 have at least one accepted later cycle (253 cells, 128 publications, 575 later cycles", "d")
add("reg.rejections", "a2", f + ["rejection_reasons_later_cycles", "no_overlap_70pct"], "the overlap rule (95), the misfit threshold (69) or reached a bound of s (11)", "d")
add("reg.signal", "a2", ["identifiability", "signal_5pct_mV_q", 1], "a median of 15 mV r.m.s.", ".0f")
add("reg.signal_low", "a2", ["identifiability", "signal_below_5mV"], "only nine of 555 evaluable cycles")
add("reg.cv", "a2", ["identifiability", "cv_rms_mV_q", "both", 1], "13 mV with both parameters, 21 mV with the translation alone and 56 mV with the scaling alone", ".0f")
add("reg.parity_s", "fig", ["fig6", "s", "pearson"], "0.95 for the capacity scale and 0.98 for the voltage translation", ".2f")
add("reg.parity_mean", "fig", ["fig6", "s", "mean_difference"], "−0.004 and +3 mV", ".3f")
b = ["balance"]
add("bal.series", "a2", b + ["series"], "Across 125 series from 74 publications", "d")
add("bal.F_obs", "a2", b + ["F_obs_q", 1], "the median loss was 0.23", ".2f")
add("bal.F_scale", "a2", b + ["F_scale_q", 1], "median contributions of 0.22 from contraction", ".2f")
add("bal.F_cut", "a2", b + ["F_cut_q", 1], "0.02 from the cut-off term", ".2f")
add("bal.r", "a2", b + ["r_bal_q", 1], "−0.01 from the remainder", ".2f")
add("bal.share", "a2", ["base", "fade10", "share_scale_q", 1], "was 97% (interquartile range 85–104%", ".0f", 100)
add("bal.share_ci", "a2", ["base", "fade10", "share_ci_pub_boot", 0], "publication bootstrap interval 93–99%", ".0f", 100)
add("bal.cut_share", "a2", ["base", "fade10", "share_cut_q", 1], "8% (4–14%)", ".0f", 100)
add("bal.above1", "a2", b + ["share_above_1"], "In 43 series the ratio exceeded 100%", "d")
add("bal.sum", "a2", b + ["sum_ratio_scale"], "0.92 for contraction and 0.10 for the cut-off", ".2f")
ag = b + ["aggregations_of_the_share"]
add("bal.with_current", "a2", ag + ["series_with_recorded_current", "median"], "94 series with a recorded current gave a median contraction share of 97%", ".0f", 100)
add("bal.with_current_n", "a2", ag + ["series_with_recorded_current", "series"], "94 series with a recorded current", "d")
add("bal.pub_weighted", "a2", ag + ["publication_weighted", "median"], "median across the 74 publications) also gave 97%", ".0f", 100)
add("branch.cycles", "explore", ["charge_curves", "cycling", "after_cycle_10", "later_cycles"], "483 later cycles, 228 series, 113 publications", "d")
add("branch.opposite", "explore", ["charge_curves", "cycling", "after_cycle_10", "charge_moves_opposite_ie_polarization"], "in 337 cases (90%)", "d")
add("branch.dis", "explore", ["charge_curves", "cycling", "after_cycle_10", "median_discharge_voltage_loss_mV"], "falls by 44 mV", ".0f")
add("branch.chg", "explore", ["charge_curves", "cycling", "after_cycle_10", "median_charge_voltage_rise_mV"], "rises by 64 mV", ".0f")
# associations
fd = ["fade"]
add("fade.series", "a3", fd + ["series"], "263 series spanning at least 20 cycles (124 publications)", "d")
add("fade.median", "explore", ["capacity_fade", "rates_per_100_cycles", "active_material_loss_q25_med_q75", 1], "The median loss was 6.3% per 100 cycles", ".1f")
add("fade.negative", "a3", fd + ["axis_range_fig8", "negative"], "In 54 series the capacity scale increased", "d")
add("fade.labels", "a3", fd + ["series_by_label", "not_reported"], "no statement is given (167 series)", "d")
add("fade.modified", "a3", fd + ["modified_vs_rest", "median", 0], "Modified SPAN loses 2.5% of the capacity scale per 100 cycles, against 7.9%", ".1f")
add("fade.modified_p", "a3", fd + ["modified_vs_rest", "mixed_normal_scores", "p"], "gives p = 0.0015", ".4f")
add("fade.modified_adj", "a3", fd + ["modified_vs_rest", "mixed_adjusted_span_ref_polymer", "p"], "p = 0.0014 after adjusting", ".4f")
qd = next(x for x in D["explore"]["fade_predictors"]["screen"] if x["outcome"] == "s_loss_100" and x["predictor"] == "doped")
addv("fade.modified_q", "explore", "fade_predictors/screen: outcome s_loss_100, predictor doped, q_BH", qd["q_BH"], "(q = 0.018; Table S", ".3f")
add("fade.modified_pub", "a3", fd + ["modified_vs_rest", "p_mann_whitney_publication_medians"], "p = 0.0055 for the medians of each publication", ".4f")
add("fade.modified_perm", "a3", fd + ["modified_vs_rest", "p_permutation_between_publications", "p"], "p = 0.016 for the permutation", ".3f")
add("fade.modified_diff", "a3", fd + ["modified_vs_rest", "difference_of_medians"], "−5.4 percentage points per 100 cycles (−7.8 to −2.1)", ".1f")
add("fade.h50", "a3", fd + ["common_horizon", "50", "modified", "median", 1], "0.7% for modified SPAN and 3.1% for the other series (63 and 141 series", ".1f")
add("fade.h100", "a3", fd + ["common_horizon", "100", "modified", "median", 0], "2.7% against 4.7%", ".1f")
add("fade.h200", "a3", fd + ["common_horizon", "200", "modified", "median", 1], "1.8% against 5.6%", ".1f")
add("fade.long", "a3", fd + ["by_span", 3, "median_modified"], "(2.5% and 2.1%)", ".1f")
pm = ["pairs_modified"]
add("fade.pairs", "a3", pm + ["pairs"], "we identified 14 pairs that compare a reported modifier", "d")
add("fade.pairs_positive", "a3", pm + ["pairs_modified_higher_scale"], "12 of 14 pairs favored the modified material", "d")
add("fade.pairs_pub", "a3", pm + ["publication_medians_positive_scale"], "positive in all 11 publications", "d")
add("fade.pairs_median", "a3", pm + ["median_over_publications_scale_points"], "(median 7.6 percentage points; sign test over publications p = 0.001", ".1f")
add("fade.pairs_no_statement", "a3", pm + ["controls_by_label", "not_reported"], "In four pairs the control has no explicit statement")
add("fade.pairs_explicit", "a3", pm + ["explicit_controls_only", "median_over_publications_scale_points"], "leaves 10 pairs in 7 publications, with positive medians in all 7 (median 8.9 percentage points; p = 0.016)", ".1f")
add("fade.pairs_explicit_p", "a3", pm + ["explicit_controls_only", "sign_test_p_publications"], "(median 8.9 percentage points; p = 0.016)", ".3f")
add("fade.sete", "a3", fd + ["Se_Te_vs_rest_unmodified", "median", 0], "2.9% per 100 cycles for selenium or tellurium (37 series, 19 publications)", ".1f")
add("fade.other", "a3", fd + ["other_modifier_vs_rest_unmodified", "median", 0], "2.4% for other modifiers", ".1f")
add("fade.carbonate", "a3", fd + ["carbonate_vs_other", "median", 0], "Carbonate cells lost 5.2% and cells with other reported electrolytes 6.7%", ".1f")
add("fade.carbonate_other", "a3", fd + ["carbonate_vs_other", "median", 1], "Carbonate cells lost 5.2% and cells with other reported electrolytes 6.7%", ".1f")
add("fade.carbonate_n", "a3", fd + ["carbonate_vs_other", "n", 1], "(135 and 125 series; 76 and 63 publications)", "d")
add("fade.carbonate_diff", "a3", fd + ["carbonate_vs_other", "difference_of_medians"], "−1.5 percentage points (−5.9 to +3.3; p = 0.38", ".1f")
add("fade.carbonate_p", "a3", fd + ["carbonate_vs_other", "p_mann_whitney_publication_medians"], "p = 0.38 for publication medians", ".2f")
add("fade.carbonate_unknown", "a3", fd + ["carbonate_vs_other_including_unknown_class", "median", 1], "gives 6.9% (p = 0.31)", ".1f")
add("fade.liquids", "a3", fd + ["carbonate_vs_other_liquids", "p_mann_whitney_publication_medians"], "5.2% and 5.4% (p = 0.76)", ".2f")
add("fade.polymer", "a3", fd + ["polymer_solid_vs_rest", "median", 0], "(9.7%; 18 series, 10 publications)", ".1f")
add("fade.polymer_p", "a3", fd + ["polymer_solid_vs_rest", "p_permutation_between_publications", "p"], "p = 0.33 for the permutation", ".2f")
add("fade.subset", "robust", ["network_series", "active_sulfur_loss_per_100", "median_carbonate"], "carbonate cells lost 1.0% and the others 5.4% per 100 cycles (p = 0.007 by series)", ".1f")
# limits
add("early.remainder", "explore", ["capacity_fade", "first_cycles", "capacity_balance_residual_q25_med_q75", 1], "median remainder −0.10", ".2f")
add("first.cells", "a6", ["first_cycle", "cells_with_ratio"], "For 315 cells from 152 publications", "d")
add("first.ratio", "a6", ["first_cycle", "ratio_q", 1], "1.32 times the capacity of the later cycle (interquartile range 1.24–1.47)", ".2f")
add("first.q1", "a3", ["first_cycle", "reported_per_g_sulfur_only", "q1_per_gS_q", 1], "median of 1,795 mAh g_S⁻¹", ",.0f")
add("first.share", "a3", ["first_cycle", "reported_per_g_sulfur_only", "share_above_1675"], "in 65% of the cells", ".0f", 100)
add("first.lino3", "a6", ["first_cycle", "dilute_ether_by_LiNO3", "True", "ratio_median"], "1.81 with LiNO₃ (38 cells, 18 publications) and 1.27 without (15 cells, 10 publications)", ".2f")
add("hyst.cells", "a6", ["unique_cells"], "(96 cells, 53 publications)", "d")
add("hyst.gap", "a6", ["gap_slowest_current_V_q", 1], "0.37 V at the slowest current (interquartile range 0.28–0.46 V)", ".2f")
add("hyst.intercept", "a6", ["gap_zero_current_V_q", 1], "gives 0.32 V (0.28–0.38 V; 57 cells)", ".2f")

def sections(text):
    """(heading, text) of every section of the manuscript, with the heading path of the section."""
    out, path, buf = [], [], []
    for ln in text.split("\n"):
        if ln.startswith("#"):
            if buf:
                out.append((" / ".join(path), "\n".join(buf)))
            level = len(ln) - len(ln.lstrip("#"))
            path = path[:level - 1] + [ln.lstrip("#").strip()]
            buf = []
        else:
            buf.append(ln)
    if buf:
        out.append((" / ".join(path), "\n".join(buf)))
    return out


def main():
    text = (HERE / "manuscript.md").read_text()
    secs = sections(text)
    for e in E:
        e["found_in"] = {t: [h for h, body in secs if t in body] for t in e["text"]}
    missing = [(e["id"], t) for e in E for t in e["text"] if t not in text]
    (HERE / "results_manifest.json").write_text(json.dumps({"entries": E, "checked_against": "manuscript.md", "missing": missing}, indent=1, default=float, ensure_ascii=False))
    print(f"{len(E)} entries; {len(missing)} strings not found in manuscript.md")
    for i, t in missing:
        print("  MISSING", i, "|", t)
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
