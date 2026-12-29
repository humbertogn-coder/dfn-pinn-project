# Results map

For every figure and table of the article: the file that holds the numbers, the script that writes that file and the
script that draws or formats it. Paths are relative to `paper/jes_revision/` unless they start at the repository root
(`results/…`, `report/…`, `configs/…`). The reproduction levels (1, 2, 3) are defined in `README.md`.

`results_manifest.json` lists the 179 numbers quoted in the running text with their source file and key.

## Main text

| Figure | Content | Numbers | Written by | Drawn by | Level |
| --- | --- | --- | --- | --- | --- |
| 1 | Overview of the method | none (schematic) | n/a | `make_figures.py` | 1 |
| 2 | Selection of the data | `results/a1_corpus_ratefits.json` (`corpus`, `rate_fits.funnel_25mV`), `results/a2_registration.json` (`funnel`); `figure_data/fig2_selection.csv` | `analysis/a1_corpus_ratefits.py`, `analysis/a2_registration.py` | `make_figures.py` | 1 |
| 3a | Surrogate against the finite-volume solver, 60 test cases | `results/a5_locked_test_set.json` (`cases`); `figure_data/fig3a_locked_test.csv` | `analysis/a5_locked_test_set.py` | `make_figures.py` | 1 |
| 3b–d | Recovery of known parameters, 20 simulated cells | `results/lispan/geometry/known_truth_v5_0.2+2.json` (repository root; in `LiSPAN_simulated_tests.zip`); frozen copy of the plotted values in `figure_data/fig3bcd_parameter_recovery.csv` | `scripts/lispan_geo_known_truth.py` | `make_figures.py` | 1 (frozen values), 2 (from the stored fits) |
| 4a | Example rate test and fit | `results/lispan/spandb_v5_rt/2019_Chen_088186_C2.json` with its points (not public); source in `companion/example_curve_sources.csv` | `scripts/lispan_spandb_fit.py` | `make_figures.py` | 3 |
| 4b | Errors of fit and prediction | `results/a1_rate_cells.csv`; `figure_data/fig4b_prediction_errors.csv` | `analysis/a1_corpus_ratefits.py` | `make_figures.py` | 1 |
| 4c | Applicability by sulfur loading | `results/a1_corpus_ratefits.json` (`rate_fits.loading`); `figure_data/fig4c_loading_groups.csv` | `analysis/a1_corpus_ratefits.py` | `make_figures.py` | 1 |
| 5a | Fitted Z against the charge-branch slope | `results/a7_flag_sensitivity.json` (`fig4a_resistance_vs_charge_branch`), `report/explore/tables/`; `figure_data/fig5a_resistance_vs_charge_slope.csv` | `report/explore/explore_spandb.py`, `analysis/a6_unique_cell_checks.py`, `analysis/a7_flag_sensitivity.py` | `make_figures.py` | 1 |
| 5b | Electrolyte pairs | `results/a3_z_pairs.csv`, `results/a3_statistics.json` (`z_pairs`); `figure_data/fig5b_electrolyte_pairs.csv` | `analysis/a3_statistics.py` | `make_figures.py` | 1 |
| 6a | V_mid against sulfur content, between and within publications | `results/a3_statistics.json` (`sulfur_content`); `figure_data/fig6a_sulfur_content_slopes.csv` | `analysis/a3_statistics.py` | `make_figures.py` | 1 |
| 6b | Ether against carbonate, U₁ | `results/a7_flag_sensitivity.json` (`fig5b_class_effects`); `figure_data/fig6b_ether_vs_carbonate_U1.csv` | `analysis/a7_flag_sensitivity.py` | `make_figures.py` | 1 |
| 7a | Example of the registration | digitized curves of `2019_Chen_9b09215_C1`, cycles 60 and 180 (not public); source in `companion/example_curve_sources.csv` | `report/explore/datasets.py` (`register`) | `make_figures.py` | 3 |
| 7b–c | Registration against the cycle fits of the continuum model | `results/a8_method_comparison.csv` and `.json` | `analysis/a8_method_comparison.py` | `make_figures.py` (`--comparison-sample restricted`, the default, or `all`) | 3 (drawn together with panel a) |
| 8a–b | Capacity balance | `results/a2_balance_series.csv`; `figure_data/fig8ab_capacity_balance.csv` | `analysis/a2_registration.py` | `make_figures.py` | 1 |
| 8c | Changes of the discharge and charge branches | `report/explore/tables/`; `figure_data/fig8c_branch_changes.csv` | `report/explore/explore_spandb.py` | `make_figures.py` | 1 |
| 9a, 9d | Capacity-scale loss by modification and by electrolyte class | `results/a3_series.csv`; `figure_data/fig9a_loss_by_modification.csv`, `fig9d_loss_by_electrolyte_class.csv` | `analysis/a3_statistics.py` | `make_figures.py` | 1 |
| 9b | Loss at equal numbers of cycles | `results/a3_series.csv`, `results/a3_statistics.json` (`fade`); `figure_data/fig9b_loss_at_equal_cycles.csv` | `analysis/a3_statistics.py` | `make_figures.py` | 1 |
| 9c | Modified and control cells of the same study | `results/a3_statistics.json` (`pairs_modified.rows`); `figure_data/fig9c_modifier_pairs.csv` | `analysis/a3_statistics.py` | `make_figures.py` | 1 |

Without the level-3 inputs `make_figures.py` leaves the stored files of Figures 4 and 7 untouched and says so;
`--empty-panels` draws their panels b and c with panel a empty. `figures/figures.json` records the numbers drawn in
each panel. Two keys of `results/a7_flag_sensitivity.json` keep the figure numbers of an earlier draft:
`fig4a_resistance_vs_charge_branch` is Figure 5a, `fig4b_electrolyte_pairs` is Figure 5b and `fig5b_class_effects`
is Figure 6b.

## Supporting Information: figures

All are drawn by `make_si_figures.py figS<n>`.

| Figure | Content | Numbers | Written by | Level |
| --- | --- | --- | --- | --- |
| S1 | Four training runs | `results/lispan_geo_runs/<run>/history.json`, `best_metrics.json` (repository root; in `LiSPAN_weights.zip`), `configs/lispan_geo_design_v5.json`, `results/a5_locked_test_set.json` | `scripts/lispan_geo_train.py`, `analysis/a5_locked_test_set.py` | 2 |
| S2 | Grid convergence of the solver | `results/a4_fv_tests.json` (`convergence`) | `analysis/a4_fv_tests.py` | 1 |
| S3 | Six examples of rate fits | stored rate fits with their points (not public); cells in `companion/example_curve_sources.csv` | `scripts/lispan_spandb_fit.py` | 3 |
| S4 | Thresholds of the voltage misfit | `results/a1_corpus_ratefits.json` (`rate_fits.thresholds`) | `analysis/a1_corpus_ratefits.py` | 1 |
| S5 | Stress tests of the registration | `results/a4_stress_rows.csv` | `analysis/a4_fv_tests.py` | 1 |
| S6 | Practical identifiability of the capacity scale | `results/a2_identifiability.csv` | `analysis/a2_registration.py` | 1 |
| S7 | Sensitivity of the registration | `results/a2_registration.json` (`sensitivity`) | `analysis/a2_registration.py` | 1 |
| S8 | Modifier contrast by horizon and by length of the test | `results/a3_series.csv`, `results/a3_statistics.json` (`fade`) | `analysis/a3_statistics.py` | 1 |
| S9 | Slope of V_mid inside single publications | `results/a3_statistics.json` (`sulfur_content`) | `analysis/a3_statistics.py` | 1 |
| S10 | First discharge | `results/a3_first_cycle.csv`, `results/a3_statistics.json` (`first_cycle`) | `analysis/a3_statistics.py` | 1 |

## Supporting Information: tables

Tables with a file in `si_tables/` are written by `make_si_tables.py` from the files listed. The others are part of
the text of the Supporting Information.

| Table | Content | File in `si_tables/` | Numbers | Written by |
| --- | --- | --- | --- | --- |
| S1 | Content of the database and selection | `S01_corpus.md` | `results/a1_corpus_ratefits.json` (`corpus`) | `analysis/a1_corpus_ratefits.py` |
| S2 | Nominal parameters | none | descriptive; values in `src/dfn_pinn/lispan/` | n/a |
| S3 | Adaptations of the model | none | descriptive | n/a |
| S4 | Grid convergence | `S04_mesh.md` | `results/a4_fv_tests.json` (`convergence`) | `analysis/a4_fv_tests.py` |
| S5 | Parameters of the surrogate and of the fit | none | descriptive; ranges in `configs/lispan_geo_design_v5.json` | n/a |
| S6 | Error of the four training runs | `S06_runs.md` | `results/lispan_geo_runs/<run>/best_metrics.json` (level 2), `results/a5_locked_test_set.json` (`runs`) | `scripts/lispan_geo_train.py`, `analysis/a5_locked_test_set.py` |
| S7 | Flags of the 128 eligible fits | `S07_flags.md` | `results/a1_corpus_ratefits.json` (`rate_fits`) | `analysis/a1_corpus_ratefits.py` |
| S8 | Selection of the rate-tested cells | `S08_rate_funnel.md` | `results/a1_corpus_ratefits.json` (`rate_fits.funnel_25mV`) | `analysis/a1_corpus_ratefits.py` |
| S9 | Thresholds of the voltage misfit | `S09_thresholds.md` | `results/a1_corpus_ratefits.json` (`rate_fits.thresholds`) | `analysis/a1_corpus_ratefits.py` |
| S10 | Recovery of known parameters | `S10_known_truth.md` | `figures/figures.json` (`fig3.known_truth_rms`); last two columns from `results/lispan/geometry/known_truth_v5_0.2+2.json` (level 2); control row from `results/a10_fixed_cathode_control.json`; note from `results/a9_review_checks.json` (`recovery_test`) | `scripts/lispan_geo_known_truth.py`, `analysis/a10_fixed_cathode_control.py`, `analysis/a9_review_checks.py` |
| S11 | Recovery of imposed changes in simulated cycling | none | stored output of `scripts/lispan_cycle_known_truth.py`: `results/lispan/cycles/known_truth_cycles.json` (repository root; in `LiSPAN_simulated_tests.zip`); summary in `docs/SPANDB_CYCLES.md` | `scripts/lispan_cycle_known_truth.py` |
| S12 | Registration of simulated curves | `S12_stress.md` | `results/a4_stress_rows.csv`, `results/a4_fv_tests.json` (`stress`) | `analysis/a4_fv_tests.py` |
| S13 | Selection of the cycling series | `S13_reg_funnel.md` | `results/a2_registration.json` (`funnel`); one row per attempted later cycle in `results/a2_registration_attempts.csv` | `analysis/a2_registration.py` |
| S14 | Terms of the capacity balance | `S14_balance.md` | `results/a2_registration.json` (`balance`), `results/a2_balance_series.csv` | `analysis/a2_registration.py` |
| S15 | Practical identifiability | `S15_identifiability.md` | `results/a2_registration.json` (`identifiability`), `results/a2_identifiability.csv` | `analysis/a2_registration.py` |
| S16 | Sensitivity of the registration | `S16_sensitivity.md` | `results/a2_registration.json` (`sensitivity`) | `analysis/a2_registration.py` |
| S17 | Applicability by electrolyte class | `S17_classes_fit.md` | `results/a1_corpus_ratefits.json` (`rate_fits.class_counts`) | `analysis/a1_corpus_ratefits.py` |
| S18 | Applicability by sulfur loading | `S18_loading.md` | `results/a1_corpus_ratefits.json` (`rate_fits.loading`), `results/a1_rate_cells.csv` | `analysis/a1_corpus_ratefits.py` |
| S19 | Class estimates of the fitted parameters | none | `report/spandb/analysis_v5_rt.json` (`B_params_by_class`; repository root) | `report/spandb/analyze_spandb.py` |
| S20 | Results with and without flagged fits | `S20_flag_sensitivity.md` | `results/a7_flag_sensitivity.json` | `analysis/a7_flag_sensitivity.py` |
| S21 | Z against the charge-branch slope | `S21_z_charge.md` | `results/a6_unique_cell_checks.json` (`fitted_Z_vs_charge_branch_slope`) | `analysis/a6_unique_cell_checks.py` |
| S22 | Electrolyte pairs (E01–E16) | `S22_z_pairs.md` | `results/a3_z_pairs.csv`, `results/a3_statistics.json` (`z_pairs`); full rows in `companion/table_S22_electrolyte_pairs.csv` | `analysis/a3_statistics.py` |
| S23 | V_mid against sulfur content | `S23_sulfur.md` | `results/a3_statistics.json` (`sulfur_content`) | `analysis/a3_statistics.py` |
| S24 | Labels of the SPAN material | `S24_labels.md` | `results/a3_statistics.json` (`fade`) | `analysis/a3_statistics.py` |
| S25 | Contrasts of the capacity-scale loss | `S25_contrasts.md` | `results/a3_statistics.json` (`fade`); all 19 contrasts in `companion/table_S25_contrasts_full.csv` | `analysis/a3_statistics.py` |
| S26 | Loss by length of the test | `S26_by_span.md` | `results/a3_statistics.json` (`fade.by_span`) | `analysis/a3_statistics.py` |
| S27 | Cycling by electrolyte class | `S27_classes_fade.md` | `results/a3_statistics.json` (`fade`) | `analysis/a3_statistics.py` |
| S28 | Modified and control cells (M01–M14) | `S28_pairs_modified.md` | `results/a3_statistics.json` (`pairs_modified`); full rows in `companion/table_S28_modifier_pairs.csv` | `analysis/a3_statistics.py` |
| S29 | Screen of 16 predictors, 48 tests | `S29_screen.md` | `results/a3_statistics.json` (`screen_48_tests`); unrounded values in `companion/table_S29_screen_48_tests.csv` | `analysis/a3_statistics.py` |
| S30 | First discharge | `S30_first_cycle.md` | `results/a3_statistics.json` (`first_cycle`), `results/a3_first_cycle.csv` | `analysis/a3_statistics.py` |
| S31 | Rate fits by property of the fit; counts without pooled tests, geometry at a limit and cycle-1 curves | `S31_deviations.md` | `results/a9_review_checks.json` (`deviations`), one row per cell in `results/a9_cell_checks.csv` | `analysis/a9_review_checks.py` |
| S32 | End capacity of the fitted curves: measurement and solver | `S32_capacity_error.md` | `results/a9_review_checks.json` (`capacity`), `results/a9_cell_checks.csv` | `analysis/a9_review_checks.py` |
| S33 | Model predictions against an interpolation between the fitted curves | `S33_baseline.md` | `results/a9_review_checks.json` (`baseline`), one row per prediction in `results/a9_prediction_baseline.csv` | `analysis/a9_review_checks.py` |
| S34 | Share of the capacity scale in rate tests and in cycling; other order of the balance | `S34_rate_share.md` | `results/a9_review_checks.json` (`rate_share`, `balance`) | `analysis/a9_review_checks.py` |
| S35 | Modifier contrast by length of the test and by reporting | `S35_modifier_length.md` | `results/a9_review_checks.json` (`modifier`) | `analysis/a9_review_checks.py` |

## Inputs of the analysis scripts

| Script | Reads | Level |
| --- | --- | --- |
| `analysis/a1_corpus_ratefits.py` | database snapshot (`$SPANDB/db`, `$SPANDB/curves`), stored rate fits `results/lispan/spandb_v5_rt/` | 3 |
| `analysis/a2_registration.py` | database snapshot | 3 |
| `analysis/a3_statistics.py` | database snapshot, `report/explore/tables/`, stored rate fits | 3 |
| `analysis/a4_fv_tests.py` | weights of `geo_v5_warm_s0`; solves the model with the finite-volume solver | 2 |
| `analysis/a5_locked_test_set.py` | weights of the four runs; solves 60 new cases | 2 |
| `analysis/a6_unique_cell_checks.py` | `report/explore/tables/`, stored rate fits | 3 |
| `analysis/a7_flag_sensitivity.py` | `report/spandb/analysis_v5_rt.csv`, `results/a3_z_pairs.csv`, `report/explore/tables/` | 1 |
| `analysis/a8_method_comparison.py` | database snapshot, stored cycle fits `results/lispan/spandb_v5_cycles_all/` | 3 |
| `analysis/a9_review_checks.py` | stored rate fits with their points, `results/a1_rate_cells.csv`, `results/a2_balance_series.csv`, `results/a3_series.csv`, `report/explore/tables/rate_capability.csv`, `report/spandb/analysis_v5_rt.csv`, stored recovery test | 3 |
| `analysis/a10_fixed_cathode_control.py` | weights of `geo_v5_warm_s0`; solves and fits 20 simulated cells (about 30 min on two cores) | 2 |

`check_inputs.py` compares the inputs at hand with `inputs_sha256.json` and stops when one is missing or differs;
`check_inputs.py --public` checks only the inputs of the public deposit.
