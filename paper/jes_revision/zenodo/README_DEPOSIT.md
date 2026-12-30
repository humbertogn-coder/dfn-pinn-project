# Code, results and trained networks for "Rate Capability and Capacity Fade in Li–SPAN Batteries: Physics-Informed Modeling and Curve Registration"

Carlos H. Guerrero Navarro, Joshua Tran and Perla B. Balbuena
Texas A&M University, College Station, Texas, United States
Corresponding author: Perla B. Balbuena (balbuena@tamu.edu)

Version 1.1.1 (https://doi.org/10.5281/zenodo.25772401). Code archive: commit `{{COMMIT}}` (tag `{{TAG}}`) of
https://github.com/humbertogn-coder/dfn-pinn-project

This deposit accompanies the article submitted to the Journal of The Electrochemical Society. The article analyses
discharge curves of lithium–sulfurized polyacrylonitrile (Li–SPAN) cells collected from 297 publications with two
methods: fits of a continuum discharge model through a physics-informed neural network that takes the cathode
geometry as input, and the registration of each later discharge curve of a cycling test on a reference curve of the
same test.

## Changes since version 1.0.0

Version 1.1.1 replaces version 1.0.0 (10.5281/zenodo.25518426) and corresponds to the submitted article. Release 1.1.0
of the repository (tag `lispan-jes-v1.1.0`) was not deposited; its changes are the first three items below.

- The specific currents of seven fitted cells (four of the 128 eligible cells) had been converted to another mass
  basis although they were already on the basis of the capacity. The cells were refitted. The counts of the selection
  did not change; a few numbers of the rate fits and of the comparison between methods did
  (`paper/jes_revision/CHANGELOG.md`).
- New checks: `analysis/a9_review_checks.py` and `analysis/a10_fixed_cathode_control.py` (Tables S31–S35 and a control
  row in Table S10).
- Corrections of this file and of `DATA_DICTIONARY.md`; `SHA256SUMS` lists every file of the deposit.
- Release 1.1.1 changes no number of the article. It brings the labels of Figure S8 and the notes of Tables S20, S31
  and S34 in line with the Supporting Information, completes two DOIs in `companion/publications.csv`
  (`companion/doi_corrections.csv`), and records in `a9_review_checks.json` that the comparison of Table S33 uses only
  points inside the time window of the surrogate and in how many of the repeated fits the loading of the model cell
  changes.

## Files

| File | Content |
| --- | --- |
| `LiSPAN_code_and_results.zip` | the Git repository at the commit above: analysis scripts, frozen result files, figures, tables of the Supporting Information, companion files and tests. The analysis of the article is in `paper/jes_revision/`; start with its `README.md` |
| `LiSPAN_weights.zip` | the four trained networks of the geometry-dependent surrogate (`best.pt`, configuration, metrics and training history of each run; `geo_v5_warm_s0` is the network used in the article) and the fixed-geometry surrogate of the comparison in Figure 3 and Table S10 (`chem_v4_warm_salt_s0`) |
| `LiSPAN_fits_without_curves.zip` | the stored fits of the continuum model: one JSON file per cell and a summary of each set: 171 cells with a rate test (141 fitted, 30 without two usable currents inside the range of the surrogate) and 77 cells with a cycling series, with fitted parameters, uncertainties, flags, misfits and predictions. The digitized points and the voltages evaluated at those points were removed |
| `LiSPAN_simulated_tests.zip` | simulated tests with data of the finite-volume solver and no published curve: recovery of known parameters in 20 cells (Figure 3, Table S10) and recovery of imposed changes in simulated cycling (Table S11) |
| `RESULTS_MAP.md` | for every figure and table of the article: result file, key, script and command |
| `DATA_DICTIONARY.md` | columns, units and sign conventions of the result files |
| `PUBLIC_MANIFEST.json` | list and SHA-256 checksum of every file inside the archives |
| `SHA256SUMS` | SHA-256 checksums of the files of this deposit |
| `LICENSE`, `LICENSE-DATA` | licenses |

## What is not included

The 8,001 digitized voltage–capacity curves and the tables of the database are not part of this deposit. The curves
were read from figures of published articles, and their redistribution has not been cleared with the publishers.
The deposit therefore gives the results derived from them: one row per cell or per series in the result files, the
fitted parameters of every cell, and the identifiers of the 297 publications with their DOIs
(`paper/jes_revision/companion/publications.csv`; three have no DOI). Requests for the database can be sent to the corresponding author.

Three panels of the article show digitized curves (Figures 4a and 7a and Figure S3). Their sources are listed in
`paper/jes_revision/companion/example_curve_sources.csv`.

## What can be reproduced

| Level | Needs | Gives |
| --- | --- | --- |
| 1 | `LiSPAN_code_and_results.zip` | the tables of the Supporting Information, the companion files, the list of quoted numbers, Figures 1–3, 5, 6, 8 and 9 and Figures S2 and S4–S10, all from the frozen result files |
| 2 | + `LiSPAN_weights.zip`, `LiSPAN_simulated_tests.zip` | the surrogate itself and its tests against the finite-volume solver (grid convergence, stress tests of the registration, 60 new test cases, control with a fixed cathode), Figure S1, Table S6 and the last columns of Table S10 from the stored files |
| 3 | + database and fits with their points (not public) | every analysis script and Figures 4, 7 and S3 |

```bash
unzip LiSPAN_code_and_results.zip && cd dfn-pinn-project
pip install -r paper/jes_revision/requirements-analysis.txt

# level 1
python paper/jes_revision/make_si_tables.py
python paper/jes_revision/make_figures.py
python paper/jes_revision/make_si_figures.py figS2 figS4 figS5 figS6 figS7 figS8 figS9 figS10
python paper/jes_revision/make_manifest.py

# level 2: the two archives contain the paths of the repository
unzip ../LiSPAN_weights.zip && unzip ../LiSPAN_simulated_tests.zip
python paper/jes_revision/check_inputs.py --public
python paper/jes_revision/analysis/a4_fv_tests.py --workers 2
python paper/jes_revision/analysis/a5_locked_test_set.py --workers 2
python paper/jes_revision/analysis/a10_fixed_cathode_control.py --workers 2
python paper/jes_revision/make_si_figures.py figS1
```

The training of the networks is not repeated by these commands (four runs of about four days on one CPU core each;
`scripts/lispan_geo_train.py`).

## Using the trained network

`best.pt` is a PyTorch checkpoint: a dictionary with the training configuration, the nominal parameters of the model,
the coefficients of the time window and the state of the network. It is read by
`dfn_pinn.lispan.geo_pinn.load_geo_model` in the code archive (`src/`), which calls `torch.load` with
`weights_only=False`; compare the checksum of the file with `PUBLIC_MANIFEST.json` before loading it.
`scripts/lispan_spandb_fit.py` shows how a rate test is fitted with the network. The network is valid inside the ranges
of `configs/lispan_geo_design_v5.json`; the article reports its error against the finite-volume solver (Figure 3a,
Table S6).

## Licenses

Code: MIT License (`LICENSE`). Result files, tables, figures, trained weights, stored fits and simulated tests:
Creative Commons Attribution 4.0 International (`LICENSE-DATA`). Material of third parties is not covered and is not
part of the code archive.

## Citation

Please cite the article and this deposit (https://doi.org/10.5281/zenodo.25772401).
