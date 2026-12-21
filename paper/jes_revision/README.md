# JES revision of the Li–SPAN manuscript (`paper/jes_revision/`)

Revision of the test manuscript of 2026-11-28 (`paper/spandb/`) for the Journal of The Electrochemical Society, following
`JES_LiSPAN_Revision_Master_Plan.md` and the group's writing-style tool. The earlier draft in `paper/spandb/` is kept
unchanged. The second revision (2026-12-20) brings in the authors' edited Word files and the repository corrections that
came with them; `REVISION_AUDIT.md` (section 9) lists what changed and why.

| File | Content |
| --- | --- |
| `manuscript.md`, `supporting_information.md` | built documents with numbered references and SI tables (do not edit; edit `src/`) |
| `src/manuscript_src.md`, `src/si_src.md` | sources with reference keys `[@O08;@N12]`, table labels `{{T:name}}` and table fragments `{{TABLE:name}}` |
| `src/si_tables/*.md` | SI tables written from the result files |
| `references.json`, `reference_crosswalk.md` | reference entries by key with the source and status of their metadata; final numbers, keys and DOIs |
| `REVISION_AUDIT.md` | completed checks, commands, changed claims and outstanding issues |
| `RELEASE_CHECKLIST.md` | what is done and what is open before submission |
| `results_manifest.json` | 149 headline numbers with source file, key, the text in which each appears and the section of the manuscript |
| `analysis/a1 … a7` | validation and correction analyses |
| `results/` | frozen outputs of `a1 … a7` |
| `figures/` | main figures 1–8 and SI figures S1–S10 (PDF and 600 dpi PNG), `figures.json` |
| `figlib.py`, `make_figures.py`, `make_figures_b.py`, `make_si_figures.py` | figure scripts |
| `make_si_tables.py`, `build.py`, `make_manifest.py` | tables, numbering and the check of the numbers |
| `make_docx.py` | Word versions (`--plain`: equations as text, for import into other editors) |
| `check_inputs.py`, `inputs_sha256.json` | inputs outside the repository, with SHA-256 checksums and package versions |

## Two levels of reproduction

**From the frozen results (repository only).** The tables, the numbering of references, the manifest and most figures are
rebuilt from `paper/jes_revision/results/` and the stored analysis tables in `report/`:

```bash
cd paper/jes_revision
python make_si_tables.py && python build.py && python make_manifest.py   # the manifest fails if a number is not in the text
python make_figures.py && python make_si_figures.py                       # Figures 3a, 6a and S3 also need the inputs below
python make_docx.py
```

**From the data and the trained weights.** Every analysis script needs inputs that are git-ignored or outside the
repository: the database snapshot (`SPANDB`), the four training runs of the surrogate (`results/lispan_geo_runs/*/best.pt`),
the stored rate fits (`results/lispan/spandb_v5_rt/`), the known-truth fits (`results/lispan/geometry/known_truth_v5_0.2+2.json`)
and the cycle fits (`results/lispan/cycles/spandb_v5_cycles_all/`). Check them first:

```bash
export SPANDB=/path/to/spandb_final            # database snapshot (db/*.csv and curves/*.csv)
python paper/jes_revision/check_inputs.py      # presence, SHA-256 against inputs_sha256.json, package versions
python report/explore/explore_spandb.py        # registration, pairs, screen (stored tables in report/explore/)
python paper/jes_revision/analysis/a1_corpus_ratefits.py
python paper/jes_revision/analysis/a2_registration.py
python paper/jes_revision/analysis/a3_statistics.py
python paper/jes_revision/analysis/a4_fv_tests.py --workers 2           # about 5 min on two cores
python paper/jes_revision/analysis/a5_locked_test_set.py --workers 2    # needs the four trained runs
python paper/jes_revision/analysis/a6_unique_cell_checks.py
python paper/jes_revision/analysis/a7_flag_sensitivity.py
```

then the commands of the first level. `python -m pytest tests/test_explore_register.py tests/test_spandb_material_label.py
tests/test_lispan_spandb_fit.py tests/test_lispan_spandb_cycles.py tests/test_lispan_geo.py` runs the unit tests of the
code used here. The digitized curves are not part of the repository; their release depends on redistribution rights.
