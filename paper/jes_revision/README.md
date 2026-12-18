# JES revision of the Li–SPAN manuscript (`paper/jes_revision/`)

Revision of the test manuscript of 2026-11-28 (`paper/spandb/`) for the Journal of The Electrochemical Society, following
`JES_LiSPAN_Revision_Master_Plan.md` and the group's writing-style tool. The earlier draft in `paper/spandb/` is kept unchanged.

| File | Content |
| --- | --- |
| `manuscript.md`, `supporting_information.md` | built documents with numbered references and SI tables (do not edit; edit `src/`) |
| `src/manuscript_src.md`, `src/si_src.md` | sources with reference keys `[@O08;@N12]`, table labels `{{T:name}}` and table fragments `{{TABLE:name}}` |
| `src/si_tables/*.md` | SI tables written from the result files |
| `references.json`, `reference_crosswalk.md` | reference entries by key; final numbers, keys, DOIs and status of the metadata |
| `REVISION_AUDIT.md` | completed checks, commands, changed claims and outstanding issues |
| `RELEASE_CHECKLIST.md` | what is done and what is open before submission |
| `results_manifest.json` | 121 headline numbers with source file, key and the text in which each appears |
| `analysis/a1 … a6` | validation and correction analyses of this revision |
| `results/` | frozen outputs of `a1 … a6` |
| `figures/` | main figures 1–8 and SI figures S1–S10 (PDF and 600 dpi PNG), `figures.json` |
| `figlib.py`, `make_figures.py`, `make_figures_b.py`, `make_si_figures.py` | figure scripts |
| `make_si_tables.py`, `build.py`, `make_manifest.py` | tables, numbering and the check of the numbers |

## Rebuild

```bash
export SPANDB=/path/to/spandb_final            # database snapshot (tables and curve points)
python paper/jes_revision/analysis/a1_corpus_ratefits.py
python paper/jes_revision/analysis/a2_registration.py
python paper/jes_revision/analysis/a3_statistics.py
python paper/jes_revision/analysis/a4_fv_tests.py --workers 2
python paper/jes_revision/analysis/a5_locked_test_set.py --workers 2     # needs the four trained runs
python paper/jes_revision/analysis/a6_unique_cell_checks.py
cd paper/jes_revision
python make_figures.py && python make_si_figures.py
python make_si_tables.py && python build.py && python make_manifest.py   # the last one fails if a number is not in the text
```

The figures need only the result files, except the example curves of Figure 6a (database) and Figures 3a and S3 (stored rate fits).
The digitized curves are not part of the repository.
