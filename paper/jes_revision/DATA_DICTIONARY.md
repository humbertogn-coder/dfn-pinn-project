# Data dictionary

Columns, units and sign conventions of the result files in `paper/jes_revision/`. JSON files are described by their
top-level keys; their nested keys carry descriptive names. `RESULTS_MAP.md` says which figure or table uses each file.

## Identifiers

| Identifier | Form | Meaning |
| --- | --- | --- |
| `paper`, `publication`, `publication_id` | `2019_Chen_088186` | one publication: year, first author, end of the DOI. `companion/publications.csv` gives the DOI |
| `cell` | `2019_Chen_088186_C2` | one cell (cathode, electrolyte and design) of a publication |
| `test`, `test_id` | `2019_Chen_088186_C2_T1` | one test of a cell |
| `curve_id` | `…_T1_K03` | one digitized curve of a test |
| `series_id` | text | one cycling series: cell, test, current and mass basis joined. Two tests of one cell at different currents are two series |
| pair `E01`–`E16` | | electrolyte pairs of Table S22 |
| pair `M01`–`M14` | | modified and control cells of Table S28 |

## Symbols and signs

| Symbol | Unit | Convention |
| --- | --- | --- |
| `s` | none | capacity scale of a later curve relative to the reference curve of its series; 1 = unchanged, below 1 = the curve is narrower along the capacity axis |
| `dV`, `dV_mV`, `delta_mV` (δ) | mV | voltage translation of the registration, V_n(q) ≈ V_ref(q/s) − δ; positive when the later curve lies below the reference |
| `rms`, `rms_mV` | mV | root-mean-square voltage misfit |
| `q_rel` | none | discharge capacity of the later cycle divided by that of the reference cycle |
| `F_obs` | none | observed fractional capacity loss, 1 − `q_rel` |
| `F_scale` | none | loss assigned to the capacity scale, 1 − `s` |
| `x_delta` | none | fraction of the scaled reference curve that is reached before the cut-off voltage after the translation δ; 1 = the cut-off is not crossed earlier |
| `F_cut` | none | loss assigned to the earlier crossing of the cut-off voltage, `s` (1 − `x_delta`) |
| `r_bal` | none | remainder of the balance, `F_obs` − `F_scale` − `F_cut` |
| `share`, `share_scale` | none | `F_scale` / `F_obs` |
| `s_loss_100` | % per 100 cycles | −100 × slope of `s` against the cycle number; positive = the capacity scale falls |
| `q_loss_100` | % per 100 cycles | the same for `q_rel` |
| `dV_100` | mV per 100 cycles | slope of δ against the cycle number |
| `Z` | Ω cm² | effective area-specific resistance of the rate fit (geometric cathode area) |
| `U1`, `U2`, `U3` (`dU0_2`) | mV | potentials of the three reaction steps; `d…` is a difference |
| `theta`, `theta_max`, `transport_load_A_m` (Θ) | A m⁻¹ | transport load of a curve; `theta_max` is the largest of a cell |
| `i_mA_g`, `current_*_mA_g` | mA g⁻¹ | reported specific current in the mass basis of the test |
| `basis`, `mass_basis_*` | text | mass to which capacities and currents refer: `S` sulfur, `SPAN` composite, `S+Se` and similar; empty = not stated |
| differences of pairs | | `b − a` in `a3_z_pairs.csv`; modified − control in the modifier pairs; first group − second group in the contrasts |

## `results/`

| File | Rows | Content |
| --- | --- | --- |
| `a1_corpus_ratefits.json` | | `corpus`: counts of Table S1; `rate_fits`: selection, thresholds, flags, classes and loading groups of the rate fits |
| `a1_rate_cells.csv` | 128 eligible cells | see below |
| `a2_registration.json` | | `funnel` (Table S13), `base` (accepted series), `balance`, `identifiability`, `sensitivity` |
| `a2_registration_attempts.csv` | 751 attempted later cycles | see below |
| `a2_balance_series.csv` | 125 series with at least 10% fade | last accepted cycle of each series with the terms of the balance |
| `a2_identifiability.csv` | 575 accepted later cycles | see below |
| `a3_statistics.json` | | `fade`, `pairs_modified`, `sulfur_content`, `first_cycle`, `z_pairs`, `screen_48_tests` |
| `a3_series.csv` | 263 series spanning at least 20 cycles | see below |
| `a3_first_cycle.csv` | 319 cells | see below |
| `a3_z_pairs.csv` | 16 pairs | see below |
| `a4_fv_tests.json` | | `convergence` (grid of the solver), `stress` (registration of simulated curves) |
| `a4_stress_rows.csv` | 240 simulated cases | see below |
| `a5_locked_test_set.json` | | 60 test cases drawn with `seed`; `runs`: error of each trained network (`mean_mV` and the other keys leave out the first 100 s and ±1% of the duration around steep voltage drops; `all_points` holds the same statistics over every point after the first 100 s); `cases`: one record per case |
| `a6_unique_cell_checks.json` | | checks with one row per cell: voltage gaps, fitted Z against the charge-branch slope, first cycle |
| `a7_flag_sensitivity.json` | | model-based results with and without flagged fits |
| `a8_method_comparison.json`, `.csv` | 118 later cycles | registration against the cycle fits of the continuum model; see below |
| `a9_review_checks.json` | | checks added in version 1.1.0 (`deviations.fit_repeated` and `baseline.time_window` in 1.1.1): `deviations`, `capacity`, `baseline`, `rate_share`, `modifier`, `balance`, `class_U1`, `resistance`, `recovery_test` (Tables S31–S35 and notes of Tables S7 and S10) |
| `a9_cell_checks.csv` | 128 eligible cells | see below |
| `a9_prediction_baseline.csv` | 212 scored predictions | see below |
| `a10_fixed_cathode_control.json` | | 20 simulated cells fitted with the geometry-dependent surrogate and a cathode fixed at 100 µm, f = 1, and with the true geometry: r.m.s. errors (`rms_*`) and one record per cell (`cells`) |

### `a1_rate_cells.csv`

| Column | Unit | Meaning |
| --- | --- | --- |
| `n_currents` | | currents of the rate test |
| `n_between`, `n_extra` | | currents not used in the fit that lie between the fitted currents (interpolation) or outside them (extrapolation) |
| `between_max` | mV | largest misfit of the interpolated predictions |
| `rms` | mV | misfit of the fit on the calibration curves |
| `w_S` | none | fitted scale factor of the capacity |
| `fv_net` | mV | largest difference between surrogate and finite-volume solver at the fitted parameters |
| `fv_data` | mV | misfit of the finite-volume solver against the data |
| `theta_max` | A m⁻¹ | largest transport load of the cell |
| `flags` | text | flags of the fit (Table S7) |
| `wall_s` | s | time of the fit |
| `thickness_reported`, `loading_reported` | true/false | whether the publication reports them |
| `class` | text | electrolyte class |
| `described` | true/false | the cell meets all applicability criteria |
| `good` | true/false | the cell is calibration-compatible |
| `loading_S_mg_cm2` | mg cm⁻² | sulfur loading |
| `fv_err_mV` | mV | as `fv_net`, from the stored analysis |

### `a2_registration_attempts.csv`

One row per later cycle on which the registration was attempted. `ref_cycle` and `reference_curve_id` identify the
reference; `outcome` is `accepted`, `no_overlap` (too little common voltage range), `edge` (s within 2% of a
search bound) or `rms` (misfit above 25 mV); one reason per cycle, in that order of precedence. `s`, `dV_mV` and `rms_mV` are empty when no registration was possible.

### `a2_balance_series.csv`

`series`: test and current of the series (`test@current`). `cycle`, `ref_cycle`: last accepted and reference cycle. `dn`: cycles
after the reference. Other columns as in the table of symbols.

### `a2_identifiability.csv`

| Column | Unit | Meaning |
| --- | --- | --- |
| `s`, `dV`, `rms` | none, mV, mV | accepted registration |
| `fixed_support_points` | | points on which every trial s is evaluated |
| `s_fixed`, `rms_fixed` | none, mV | optimum on the fixed support |
| `min_at_edge_of_profile` | true/false | the profile of the misfit has its minimum at an end of the scanned range |
| `s_lo_3`, `s_hi_3`, `open_3` (also `_5`, `_10`) | none | range of s whose misfit stays within a voltage noise of 3 mV (5 mV, 10 mV) of the best one, that is misfit² ≤ minimum² + noise²; `open` = the range is not closed inside the scan |
| `signal_5pct_mV` | mV | r.m.s. voltage change for a 5% change of s with δ re-optimized |
| `slope_mean_mV_per_10pct` | mV | mean voltage drop of the reference curve over 10% of its capacity |
| `cond_scaled` | none | condition number of the scaled sensitivities of s and δ |
| `cv_both`, `cv_shift`, `cv_scale` | mV | blocked cross-validation error with both parameters, with δ only and with s only |

### `a3_series.csv`

`class`: electrolyte class. `material`: identifier of the SPAN material. `label3`: `unmodified_stated`, `Se`,
`Te`, `other` or `not_reported`. `modified`: `label3` is `Se`, `Te` or `other`. `span`: cycles between the reference
and the last accepted cycle. `s_loss_at50`, `s_loss_at100`, `s_loss_at200`: loss of the capacity scale in percent at
50, 100 and 200 cycles after the reference, interpolated inside the series (empty when the series is shorter).
`median_rms`: median misfit of the accepted later cycles in mV.

### `a3_first_cycle.csv`

`basis_reported`: mass basis of the publication. `q1_per_gS`: first discharge capacity in mAh per gram of sulfur.
`converted_from_another_basis`: the value was converted with the reported sulfur content. `q1_over_q2`: first
discharge capacity divided by that of a cycle between 2 and 5 of the same test. A column is empty when the quantity
is not available.

### `a3_z_pairs.csv`

Two cells `a` and `b` of one publication that differ in the electrolyte (`kind`: what differs; `paper`: first author and
year, the identifier is the first part of the cell names). `Z_a`, `Z_b`,
`dZ_b_minus_a` in Ω cm²; `sd`: standard deviation of the difference from the fits; `z` = difference / sd; `dU0_2_mV`:
difference of the potential of step 2; `dR_charge`, `dR_discharge`: differences of the slopes of the mean charge and
discharge voltage with current, in Ω cm²; `flags_a`, `flags_b`: fit flags; `box_edge`: for each cell, whether a
parameter of its fit lies at a bound; `loading`: sulfur loadings of the two cells (mg cm⁻²). `Z_a`, `Z_b` and
`dZ_b_minus_a` are empty for the three pairs without a reported sulfur loading; `dZ_stored` is the difference used in
Table S22: equal to `dZ_b_minus_a` where that exists, otherwise the difference per area of the model cell.

### `a4_stress_rows.csv`

One simulated case: `geometry`, `chem` (set of reaction parameters), `rate`, `scenario` and `kind` (the imposed
change). `s_true`: imposed scale; `dV_IR_mV`: imposed ohmic shift. `s_sd`, `delta_sd_mV`: spread over repeated noise
draws. Other columns as in the table of symbols.

### `a8_method_comparison.csv`

`s_model`, `dV_model_mV`, `rms_model_mV`: cycle fit of the continuum model, relative to its reference cycle.
`s_registration`, `dV_registration_mV`, `rms_registration_mV`: registration of the same two curves.
`registration_outcome`: as in `a2_registration_attempts.csv`. `eligible_rate_cell`: the cell is one of the 128
eligible rate-tested cells. `cycling_test_nominal_ambient`: the cycling test is at nominal ambient or unreported
temperature. `in_restricted_sample`: registration accepted, cell eligible and test at nominal ambient (112 rows).

### `a9_cell_checks.csv`

One row per eligible rate-tested cell. `pooled_tests`: no rate test of the cell has two currents and the curves of all
its tests were pooled. `fitted_curves_from_different_tests`: the two fitted curves belong to different tests.
`geometry_set_to_a_limit`: f or the thickness is at a limit of the trained range. `fitted_curve_labeled_cycle_1`: a
fitted curve carries the label cycle 1. `current_basis_note`: note of the fitting script on the basis of the current.
`mass_basis_unknown`: the mass basis of the capacity is not stated. `separator_not_polyolefin`: a separator other
than a polyolefin is reported. `data_beyond_time_window`: flag of Table S7. `geometry_refitted_with_u`: the fit was
repeated because the fitted u differed from its first estimate by more than about 5%. `loading_source`: how the
loading of the model cell was set (`w_S x loading (data basis)`: u times the loading on the capacity basis;
`typical utilization x loading_S`: sulfur loading with a capacity on another basis; `prior (no loading)`: no loading
reported). `loading_rescaled_with_u`: the fit was repeated and the loading of the model cell changed with u (first
source only). `thickness_reported_um`, `thickness_used_um`, `f_used`: cathode of
the model cell. `Z_ohm_cm2`, `flag_resistance_at_lower_bound`: fitted resistance and its flag (`Z_CC_zero` of the fitting tool:
within 2% of the range of Z from its lower bound, that is, below 40 Ω cm²). `currents_in_test`,
`held_out_currents`, `scored_predictions`: currents of the test, currents not fitted, predictions with an error.
`i_slow_A_g`, `i_fast_A_g`: the two fitted specific currents (mass basis of the source). `q_end_measured_*`: last
fitted point divided by 0.90 (mAh g⁻¹, basis of the source); `q_end_solver_*`: end capacity of the finite-volume solver
at the fitted parameters (cut-off 1.0 V). `fv_net`: r.m.s. difference between solver and surrogate (mV). `theta_max`:
transport load at the fastest fitted current (A m⁻¹). `util_S`: scale factor per gram of sulfur.

### `a9_prediction_baseline.csv`

One row per scored prediction with at least ten points inside both fitted curves. `kind`: interpolation or
extrapolation in the current. `share_of_points_compared`: share of the points of the predicted curve whose capacity is
reached by both fitted curves. `rmse_model_all_points_mV`: error of the model over all scored points (Figure 4b).
`rmse_model_mV`, `rmse_linear_in_current_mV`, `rmse_linear_in_log_current_mV`: errors on the compared points of the
model and of the voltage interpolated or extrapolated at equal capacity between the two fitted experimental curves.
`points_compared`: number of compared points. `share_of_points_in_time_window`: share of the points of the predicted
curve inside the time window of the surrogate (`coverage` of the stored fit). `points_beyond_time_window_left_out`:
points inside both fitted curves and beyond the window, which are not compared (none in this release).

## `companion/`

| File | Content |
| --- | --- |
| `publications.csv` | 297 publications: identifier, DOI, year, first author, journal |
| `doi_corrections.csv` | two DOIs that the database snapshot holds cut short: identifier, value in the database, completed DOI, note |
| `table_S22_electrolyte_pairs.csv` | Table S22 with identifiers, electrolytes, flags and unrounded values |
| `table_S25_contrasts_full.csv` | all 19 contrasts; p-values of the mixed model on normal scores, of the Mann–Whitney test on publication medians, of the permutation between publications and of the Mann–Whitney test on series |
| `table_S28_modifier_pairs.csv` | Table S28 with identifiers, tests, currents, mass bases and unrounded differences (percentage points; mV) |
| `table_S29_screen_48_tests.csv` | 48 tests: standardized slope with 95% interval, p, Benjamini–Hochberg q, Spearman coefficient |
| `example_curve_sources.csv` | cell and DOI of the curves shown in Figures 4a, 7a and S3 |

## `figure_data/`

One CSV per panel of the main-text figures, with self-describing column names and units in the names (`_mV`,
`_ohm_cm2`, `_A_m`, `_percent`, `_points` for percentage points). Panels 4a and 7a show digitized curves and have no
file.

## Public packages (Zenodo)

| Package | Content |
| --- | --- |
| `LiSPAN_weights.zip` | `results/lispan_geo_runs/<run>/`: `best.pt` (PyTorch checkpoint selected during training: configuration, nominal parameters, time window and state of the network), `config.json`, `best_metrics.json`, `final_metrics.json`, `history.json` for the four runs; `geo_v5_warm_s0` is the network used. `results/lispan_chem_runs/chem_v4_warm_salt_s0/`: `final.pt`, `config.json`, `final_metrics.json` of the fixed-geometry surrogate |
| `LiSPAN_fits_without_curves.zip` | `fits_without_curves/rate_fits/` and `fits_without_curves/cycle_fits/`, one JSON per cell: fitted parameters, uncertainties, flags, misfits and predictions of every cell. The arrays of digitized points and of the voltages evaluated at those points were removed; `n_points` records their length |
| `LiSPAN_simulated_tests.zip` | `results/lispan/geometry/known_truth_v5_0.2+2.json`: recovery of known parameters in 20 simulated cells; `results/lispan/cycles/known_truth_cycles.json`: cycle fits of simulated aged cells (18 combinations of geometry, reaction parameters and rate) |
