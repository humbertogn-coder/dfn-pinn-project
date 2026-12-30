# Changelog of the Li–SPAN analysis (`paper/jes_revision/`)

Only changes that affect a number, a figure, a table or what can be reproduced are listed.

## 1.1.1 — 2026-12-30 (labels and notes in line with the article; no number of the article changed)

Corrected wording
- Table S31: the first row read "Loading of the model cell rescaled by the fitted u and the fit repeated" (104 cells).
  The fit is repeated when the fitted u differs from its first estimate by more than about 5% (|ln ratio| > 0.05). The
  loading of the model cell changes with u only when the loading on the capacity basis is known: 74 of the 104 cells.
  In the other 30 the loading is assumed (19 without a reported loading, 11 with a sulfur loading and a capacity on
  another basis), so the repeated fit has the same model cell. The row now reads "Fit repeated after the
  capacity-scale check" and the note gives the two counts (`a9_review_checks.json`, `deviations.fit_repeated`;
  columns `loading_source` and `loading_rescaled_with_u` of `a9_cell_checks.csv`).
- Table S34, note: the correlation of 0.96 between s and the relative capacity uses the last accepted cycle of each of
  the 273 series (`report/explore/tables/cycling_last_cycle.csv`), not every accepted cycle. The note also says that
  the values at five times the lowest current are interpolated in the logarithm of the current ratio and that cycling
  curves are grouped by current when it is reported.
- Table S20, note, and the message of the flag `Z_CC_zero` in `src/dfn_pinn/lispan/two_curve.py`: "resistance at zero"
  became "resistance near its lower bound". The flag covers the lowest 2% of the range (below 40 Ω cm²; the largest
  flagged value among the cells that meet all criteria is 37.6 Ω cm²). The stored fits keep the earlier message.
- Figure S8b: the groups of test length are labeled 20–59, 60–149, 150–399 and ≥ 400 cycles, as in Table S26, and the
  counts under the axis are labeled "comparison group / modified". The data are the same.

Added checks
- `analysis/a9_review_checks.py`, comparison with interpolation between the fitted curves (Table S33): the script now
  applies the time window of the surrogate explicitly and counts the points that it removes
  (`baseline.time_window`). None of the 14,231 compared points lies beyond the window (five predictions have points
  beyond it, all outside the capacity range of the two fitted curves), and the error stored by the fitting script is
  reproduced for the 212 predictions. Table S33 is unchanged. New columns in `a9_prediction_baseline.csv`:
  `points_compared`, `share_of_points_in_time_window`, `points_beyond_time_window_left_out`.

Companion files
- `companion/publications.csv`: two DOIs that the database snapshot holds cut short were completed
  (`2002_NR_409520020705`, `2019_Liu_1016`). The corrections are in `companion/doi_corrections.csv` and are applied by
  `make_si_tables.py` only while the snapshot holds the cut value.

Release
- `zenodo/make_packages.py --finalize ... --split-mib N` stores the code archive as parts of at most N MiB and writes
  the instructions to join them into the README of the deposit.
- Release 1.1.0 was tagged in the repository and not deposited on Zenodo; the deposit 10.5281/zenodo.25772401 is
  release 1.1.1.

## 1.1.0 — 2026-12-29 (revision after internal review, before submission)

Corrected data
- Specific currents of seven fitted cells, four of them among the 128 eligible cells. `scripts/lispan_spandb_fit.py`
  converted a current to the mass basis of the capacity whenever the basis recorded for the test differed from it.
  That basis is the one of the C-rate definition, not necessarily the one of the current. The script now compares the
  current per 1 C with 1,672 mA g⁻¹ on each basis and converts only when needed (`current_basis_from_c_rate`, with a
  test). Eligible cells: `2024_Simanjuntak_144571_C1` (current had been 3.28 times too high) and
  `2018_Huang_c8ta03061h_C1` to `_C3` (2.4 times too low). Not eligible (tested at 60 or 70 °C):
  `2012_Weret_052207jes_C1`, `_C2` and `2021_Zhang_1c00381_C1`. No other fitted cell has a converted current.
- The seven cells were refitted (`results/lispan/spandb_v5_rt`; the other 134 fits are the stored ones). The counts of
  the selection did not change (94 calibration-compatible, 54 meet all criteria, 33 interpolation-tested).
  Huang C2 became calibration-compatible without meeting all criteria; Simanjuntak C1 is no longer
  calibration-compatible; the fitted resistance of Huang C1 fell from 207 to 67 Ω cm².
- Cycle fits of the continuum model (`results/lispan/cycles/spandb_v5_cycles_all`): the four refitted cells that have
  a cycling series were fitted again. Only the series of Huang C2 changed its result and became usable.

Numbers that changed
- Interpolated predictions 154 (was 155), median 26 mV (25); extrapolated predictions 58 (56), median 37 mV.
- Flags of Table S7: poorly identified 59 (58), resistance at the lower bound 34 (35), beyond the window 34 (33),
  correlated 33 (32). Table S9 (thresholds of 15, 35 and 50 mV), Table S17 (carbonate 49, dilute ether 19
  calibration-compatible), Table S18 (lowest loading group 21 calibration-compatible; calibration-only trend 0.31,
  p = 0.015), Table S19 (class effects, mainly "other liquid") and Table S20 (U₁: +14 to +79, p = 0.0048).
- Comparison of registration with the cycle fits (Figure 7b,c): 112 later cycles from 45 cells of 31 publications
  (r = 0.94 and 0.99); all 118 cycles from 46 cells: 0.96 and 0.98. Series usable for the cycle fits: 48 (47);
  model-selected subset: 43 series, 41 cells, 29 publications (carbonate 1.0%, others 5.7% per 100 cycles).
- Computing time per cell: quartiles 68–93 s (68–92 s).
- Unchanged: corpus, registration, capacity balance, modifier contrasts, first cycle, hysteresis, surrogate tests.

New analyses
- `analysis/a9_review_checks.py` → `results/a9_review_checks.json`, `a9_cell_checks.csv`,
  `a9_prediction_baseline.csv`: properties of the fits that the text did not state (pooled tests, fitted curves from
  different tests, geometry at a limit of the trained range, loading rescaled with u, data beyond the time window)
  with the counts without those cells; end capacity of the fitted curves against the solver; model predictions
  against a linear interpolation between the two fitted curves; share of the capacity scale in rate tests; modifier
  contrast by length of the test; capacity balance with the other order of its terms; U₁ contrast with standard
  errors clustered by publication; resistance flag; two readings of the recovery test.
- `analysis/a10_fixed_cathode_control.py` → `results/a10_fixed_cathode_control.json`: the 20 simulated cells fitted
  with the geometry-dependent surrogate and a cathode fixed at 100 µm, f = 1 (the separator is the right one), as a
  control of the "fixed geometry" row of Table S10, which uses the fixed-geometry surrogate with another separator.
- `analysis/a5_locked_test_set.py` also stores the error over every point after the first 100 s (`all_points`); the
  reported error leaves out ±1% of the duration around steep voltage drops.
- Tables S31–S35 (`si_tables/`), a control row in Table S10, notes under Tables S6, S7 and S10.

Corrections of the release files of 1.0.0
- `zenodo/README_DEPOSIT.md` and the Zenodo description: 171 cells with a rate test, of which 141 were fitted (the
  text said "171 cells with a rate fit"); the publication list has a DOI for 294 of the 297 publications.
- `DATA_DICTIONARY.md`: `s_lo_3`, `s_hi_3`, `open_3` (and `_5`, `_10`) refer to a voltage noise of 3, 5 and 10 mV,
  not to percentages.
- `make_figures.py` draws Figure 7b,c with the restricted comparison sample by default, as the article does.
- `make_manifest.py` follows the wording of the submitted text and lists the numbers of the new checks.
- `make_si_tables.py`: Table S26 labels its groups as 20–59, 60–149, 150–399 and ≥ 400 cycles (the groups did not
  change); Table S7 names the resistance flag by its rule.
- `zenodo/set_doi.py` can replace the DOI of an earlier version of the record.
- The curves digitized from publications of third parties (`data/literature_span/`, `data/span_natmater2026/`,
  `results/lispan/paper_digitized/`; 80 files) are no longer tracked. They remain in the Git history before this
  version, like the text of the article. Scripts of earlier stages of the project that read them need local copies.

## 1.0.0 — 2026-12-22 (version submitted to the Journal of The Electrochemical Society)

Numbers
- Table S13: the 176 rejected later cycles are now counted by reason in the same pass that registers them:
  96 without enough overlap, 11 with s at a search bound, 69 with a misfit above 25 mV. The earlier count by
  subtraction gave 95 for the first reason and did not add up to the total. No other number changed.
- New analysis `a8_method_comparison.py`: registration against the stored cycle fits of the continuum model on the
  same pairs of curves. 116 later cycles from 45 cells of 31 publications (r = 0.95 for s, 0.98 for δ); 110 cycles from
  44 cells of 30 publications after excluding four cycles with a registration misfit above 25 mV and the three cycles
  of a cell that is not eligible in the rate analysis and was cycled outside nominal ambient (r = 0.94 and 0.98).

Files
- New `results/a2_registration_attempts.csv` (one row per attempted later cycle with its outcome),
  `results/a3_first_cycle.csv`, `results/a8_method_comparison.json/.csv`; `results/a3_series.csv` now carries the
  series key (`series_id`, test, current, mass basis).
- `make_figures.py` draws the nine figures of the submitted article and writes `figure_data/` (one CSV per panel).
  The earlier eight-figure layout was removed.
- `make_si_tables.py` writes `si_tables/S<number>_<name>.md` with the numbering of the submitted Supporting
  Information and the companion files in `companion/`.
- `make_manifest.py` lists 137 quoted numbers and checks them against the two Word files given on the command line.
- `check_inputs.py`: an input without a recorded checksum is now an error; `--write` refuses to record checksums
  while an input is missing; `--public` checks only the inputs of the public deposit.
- `zenodo/make_packages.py` writes the packages of the archived deposit; the fits are distributed without the
  digitized points.
- The text of the article (`manuscript.md`, `supporting_information.md`, their sources and build scripts) is no
  longer in the repository. It remains in the Git history before this version.
- `RESULTS_MAP.md`, `DATA_DICTIONARY.md`, `requirements-analysis.txt`, `LICENSE`, `LICENSE-DATA`, `CITATION.cff`,
  `zenodo/README_DEPOSIT.md`, `zenodo/zenodo_metadata.json`.
- `.gitattributes` keeps the curves digitized from publications of third parties, a draft of a different article
  and internal notes out of the release archives. They remain in the repository.
- Text files are read and written as UTF-8 with LF line endings on every platform.

## 2026-12-20 (second revision)

- Authors' edits of the text; contrasts between electrolyte classes (Table S25), pairs with explicitly unmodified
  controls (Table S28), sensitivity of the model-based results to the fit flags (`a7_flag_sensitivity.py`,
  Table S20).
- `a4_fv_tests.py`: the ohmic shifts of the stress tests are converted with the geometric cathode area
  (units fix; Table S12 and Figure S5 were rewritten).
- Cycling series are identified by cell, test, current and mass basis (`series_id`), so that two tests of one cell
  are no longer merged.

## 2026-12-17 (first revision)

- Analyses `a1`–`a6`: corpus and selection of the rate fits, audit of the registration (selection, capacity balance,
  practical identifiability, sensitivity), statistics with one value per publication, tests of the finite-volume
  solver, locked test of the surrogate on 60 new cases, checks with one row per cell.
