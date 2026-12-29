# Li–SPAN: rate capability and capacity fade from published discharge curves

Analysis code and frozen results of the article

> C. H. Guerrero Navarro, J. Tran and P. B. Balbuena, *Rate Capability and Capacity Fade in Li–SPAN Batteries:
> Physics-Informed Modeling and Curve Registration* (submitted to the Journal of The Electrochemical Society).

The archived release, with the trained networks and the stored fits, is on Zenodo (https://doi.org/10.5281/zenodo.25772401); see
`zenodo/README_DEPOSIT.md`. The text of the article is not part of this repository.

## What is here

| Path | Content |
| --- | --- |
| `analysis/a1 … a8` | analysis scripts: corpus and rate fits, registration, statistics, solver tests, locked test of the surrogate, one row per cell, fit flags, comparison of the two methods |
| `results/` | frozen outputs of `a1 … a8` (JSON and CSV) |
| `figures/` | Figures 1–9 and S1–S10 (PDF and 600 dpi PNG) and `figures.json`, the numbers drawn |
| `figure_data/` | the numbers of the main-text panels, one CSV per panel |
| `si_tables/` | tables of the Supporting Information as written from the result files |
| `companion/` | companion files of the Supporting Information: identifiers of the publications, full rows and unrounded values of Tables S22, S25, S28 and S29, sources of the example curves |
| `RESULTS_MAP.md` | for every figure and table: result file, key, script and command |
| `DATA_DICTIONARY.md` | columns, units and sign conventions of the result files |
| `results_manifest.json` | the numbers quoted in the article with their source file and key |
| `inputs_sha256.json`, `check_inputs.py` | checksums of the inputs that are not in the repository |
| `zenodo/` | script, README and metadata of the archived deposit |
| `CHANGELOG.md` | changes of substance between the versions of the analysis |

## What can be reproduced

| Level | Needs | Gives |
| --- | --- | --- |
| 1. From the frozen results | this repository | the tables of the SI, the companion files, the manifest, Figures 1–3, 5, 6, 8, 9 and S2, S4–S10 |
| 2. With the public deposit | + `LiSPAN_weights.zip`, `LiSPAN_simulated_tests.zip` | the surrogate itself, its tests against the finite-volume solver (`a4`, `a5`, `a10`), Figure S1, Table S6 and the last columns of Table S10 from the stored files |
| 3. Complete | + database snapshot and the fits with their points (not public) | every analysis script (`a1 … a9`), Figures 4, 7 and S3 |

The digitized curves and the tables of the database are not distributed: the curves were read from figures of
published articles and their redistribution has not been cleared. The public deposit therefore contains the fitted
parameters of every cell without the digitized points. `companion/publications.csv` lists the DOI of each publication.

## Commands

All commands are run from the repository root.

```bash
pip install -r paper/jes_revision/requirements-analysis.txt     # versions with which the frozen results were written

# Level 1: tables, companion files, figures and manifest from the frozen results
python paper/jes_revision/make_si_tables.py
python paper/jes_revision/make_figures.py          # Figures 4 and 7 keep their stored files without the level-3 inputs
python paper/jes_revision/make_si_figures.py figS2 figS4 figS5 figS6 figS7 figS8 figS9 figS10
python paper/jes_revision/make_manifest.py

# Level 2: unpack the public packages at the repository root, then
python paper/jes_revision/check_inputs.py --public
python paper/jes_revision/analysis/a4_fv_tests.py --workers 2
python paper/jes_revision/analysis/a5_locked_test_set.py --workers 2
python paper/jes_revision/analysis/a10_fixed_cathode_control.py --workers 2
python paper/jes_revision/make_si_figures.py figS1

# Level 3: database snapshot and complete fits at hand
export SPANDB=/path/to/spandb_final
python paper/jes_revision/check_inputs.py
python report/explore/explore_spandb.py
for a in a1_corpus_ratefits a2_registration a3_statistics a6_unique_cell_checks a7_flag_sensitivity a8_method_comparison a9_review_checks; do
    python paper/jes_revision/analysis/$a.py
done
python paper/jes_revision/make_figures.py && python paper/jes_revision/make_si_figures.py
```

`make_manifest.py --manuscript MS.docx --si SI.docx` checks that each quoted number appears in the text with its
context (it needs `pandoc`); the two files are not in the repository (`submitted/` is ignored by Git).

At level 1 the scripts say which parts they keep as stored: Table S6 and the last two columns of Table S10 need the
public packages, and Figures 4 and 7 need the digitized curves (`make_figures.py --empty-panels` draws their panels b
and c with panel a empty). Without those inputs the stored tables and figures are left untouched.

Not rerun by these commands: the training of the surrogates (`scripts/lispan_geo_train.py`, four runs of about four
days on one CPU core each), the rate fits of the database (`scripts/lispan_spandb_fit.py`), the cycle fits with the
continuum model (`scripts/lispan_spandb_cycles.py`) and the simulated recovery test
(`scripts/lispan_geo_known_truth.py`). Their stored outputs are read.

## Tests

```bash
python -m pytest -q tests/test_explore_register.py tests/test_spandb_material_label.py tests/test_lispan_spandb_fit.py \
    tests/test_lispan_spandb_cycles.py tests/test_lispan_geo.py
```

## Licenses

Code: MIT (`LICENSE`). Result files, tables, figures and trained weights of this work: CC BY 4.0 (`LICENSE-DATA`).
Material digitized from publications of third parties is not covered by these licenses.
