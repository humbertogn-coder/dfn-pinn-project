# Changelog of the Li–SPAN analysis (`paper/jes_revision/`)

Only changes that affect a number, a figure, a table or what can be reproduced are listed.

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
