# Revision audit: Li–SPAN manuscript for the Journal of The Electrochemical Society

Date of the audit: 2026-12-18. Specification: `JES_LiSPAN_Revision_Master_Plan.md` (owner's upload of 2026-12-17). Style guide: the group's publication-style tool (`balbuena-group-writing-style`).

Sections 1–8 record the first revision (2026-12-18). Section 9 records the second revision (2026-12-20), made from the authors' edited Word files; where the two differ, Section 9 prevails.

This document records what was checked, what was run, what changed and what remains open. It separates three kinds of statements throughout: **done** (executed in this revision, with the command and the output file), **stored** (a result of an earlier analysis that was read but not recomputed) and **not done** (proposed in the plan and not executed).

## 1. Inputs and their limits

| Input | Status |
| --- | --- |
| Revision plan (681 lines) | read in full; used as the specification |
| Group style tool | read; every draft was checked with `scripts/check_style.py` |
| Manuscript and SI to revise | the working document of 2026-11-28 (repository copy `paper/spandb/manuscript.md`, `supporting_information.md`) |
| “Revised” DOCX files with 30 references that the plan cites | **not provided**. The text was built from the 2026-11-28 draft and the reference crosswalk of the plan (Section 9.6). If the DOCX contains edits that are not in the plan, they are not in this revision |
| Repository | clone of `humbertogn-coder/dfn-pinn-project` (HEAD bfa4724) plus the uncommitted work of 2026-11-19 to 11-28 from the owner's transfer archives |
| Database | final snapshot of 2026-11-14 (tables and curve points) |
| Article PDFs | not available in the workspace; no statement of this revision was checked against an original article |

## 2. What was run

All commands are run from the repository root with `SPANDB` pointing to the database snapshot. Outputs are in `paper/jes_revision/results/`.

| Step | Command | Output | Wall time |
| --- | --- | --- | --- |
| Reproduction of the stored analysis | `python report/explore/explore_spandb.py` | identical to the stored `explore_spandb.json` (two values differ at 1e-8) | 36 s |
| Corpus, rate-fit funnel, thresholds, loading | `python paper/jes_revision/analysis/a1_corpus_ratefits.py` | `a1_corpus_ratefits.json`, `a1_rate_cells.csv` | not recorded |
| Registration funnel, balance, identifiability, sensitivity | `python paper/jes_revision/analysis/a2_registration.py` | `a2_registration.json`, `a2_identifiability.csv`, `a2_balance_series.csv` | not recorded |
| Labels, contrasts, horizon, pairs, sulfur content, first cycle, screen | `python paper/jes_revision/analysis/a3_statistics.py` | `a3_statistics.json`, `a3_series.csv`, `a3_z_pairs.csv` | not recorded |
| Grid convergence and stress tests of the registration | `python paper/jes_revision/analysis/a4_fv_tests.py --workers 2` | `a4_fv_tests.json`, `a4_stress_rows.csv` | 260 s |
| Locked test set of the surrogate (60 new conditions) | `python paper/jes_revision/analysis/a5_locked_test_set.py --workers 2` | `a5_locked_test_set.json`, 60 reference files | 152 s for the evaluation step |
| One row per cell; first-cycle denominators | `python paper/jes_revision/analysis/a6_unique_cell_checks.py` | `a6_unique_cell_checks.json` | < 1 s |
| Figures | `python paper/jes_revision/make_figures.py`; `python paper/jes_revision/make_si_figures.py` | 18 figures, PDF and 600 dpi PNG, `figures/figures.json` | 30 s |
| SI tables, numbering, manifest | `make_si_tables.py`; `build.py`; `make_manifest.py` | 24 table fragments, `manuscript.md`, `supporting_information.md`, `reference_crosswalk.md`, `results_manifest.json` | < 5 s |
| Unit tests of the fit tool, selection rules, labels, registration, geometry | `pytest tests/test_explore_register.py tests/test_spandb_material_label.py tests/test_lispan_spandb_fit.py tests/test_lispan_spandb_cycles.py tests/test_lispan_geo.py` | 23 passed | 10 s |

Not rerun: training of the surrogate, the rate fits of the database (`results/lispan/spandb_v5_rt/`), the cycle fits with the continuum model, the known-truth fits. Their stored outputs were read.

`make_manifest.py` checks 121 headline numbers: each is read from a result file and must appear in `manuscript.md` with the stated formatting. All 121 are found.

## 3. Consistency audit C01–C19

| ID | Finding | Action | Status |
| --- | --- | --- | --- |
| C01 | 298 records are marked for extraction (106 + 175 + 17). One (`2022_IFNJDBM_5327`, Nano Res., doi 10.1007/s12274-022-5327-x) is a review without original data. Cells exist for 297 publications; 281 have digitized curves. No DOI is duplicated; 5 records have no DOI | text, Fig. 1a and SI Table S1 state 298 records and 297 publications with the reason | **resolved**. Search sources, terms and dates are not recorded anywhere: **open, authors** |
| C02 | 2,651 of 7,317 curves state a temperature; 2,103 are at 15–35 °C, 548 outside, 4,666 unstated; 6,769 selected. The “11 versus 8” difference: 8 cells have no test in the set and are excluded; 3 cells of one publication (He 2022) were refitted with their 22 °C test | “room temperature” replaced everywhere by “nominal ambient or temperature not reported”; sensitivity with stated 15–35 °C only (98 series, 39 publications): share 0.97, modifier contrast 2.2 vs 8.8 (p = 0.037), carbonate p = 0.18 | **resolved** |
| C03 | The SI cited “ref 5” for the separator and the nominal cell | all citations of the model, the nominal cell and its separator now point to Simanjuntak et al. (key O08). The physical constants of SI Table S2 are those of the implementation; they were **not** compared with the original article (no PDF) | **partly resolved**; comparison with the source **open, authors** |
| C04 | Thickness is reported for 14 of 128 eligible cells, loading for 95, neither for 32 | stated in Methods, Limitations and SI S4; the refits at other porosities and loadings enter the uncertainty | **resolved** (as disclosure) |
| C05 | The run used was chosen among four after its error on the 72 “test” cases was seen | the 72 cases are now called validation; a locked test set of 60 random conditions was drawn afterwards and evaluated once: mean 1.96 mV, median 0.53, max 17.7; 82% below 2 mV, 88% below 5 mV; mean 0.70 mV for Θ ≤ 0.006 (52 cases), 10.2 mV above (8 cases). The four runs rank identically. The target (mean < 2 mV, every case < 5 mV) is reported as **not met** | **resolved**. Limit: the locked set reaches Θ = 0.015 A m⁻¹, the validation set 0.024 |
| C06 | “54 described” mixed calibration and prediction | 128 eligible = 23 with two usable currents + 105 with more; 88 with a scored interpolated prediction. 94 calibration-compatible → 81 → 78 → 57 interpolation-tested (33 pass) + 21 calibration-only = 54. Thresholds 15/25/35/50 mV: 12/54/67/76. No number of the 141-cell analysis is used except in the funnel and the record of corrections | **resolved** |
| C07 | 95 plotted versus 93 in the regression: the stored model filtered on the electrolyte class and dropped 2 cells with class “not reported” | regression on all 95: odds ratio 0.32 (0.16–0.64), p = 0.0014; both models in SI Table S18. **New finding**: the table of rate tests with both branches has 98 rows for 96 cells (two cells twice); “56/46/28 cells” were rows. Now 55/45/27 cells, ρ = 0.58/0.71/0.79; gap 0.37 V (96 cells); intercept 0.32 V (57 cells) | **resolved** |
| C08 | Table S9 used B − A in database order; the earlier Fig. 4b drew each of six pairs with a negative sign (e.g. Chen 2018 +20 in the table, −20 in the figure) | Fig. 4b is a forest plot of all 16 pairs with B − A; the table and the figure are generated from the same file. Li 2017 (2 pairs) and Liu 2024: loading not reported, so ΔZ is per model area; Li 2017 and Chen 2020 have parameters at a bound and are marked. The original articles were not consulted | **resolved** for orientation; source check **open, authors** |
| C09 | “p = 0.001” in Fig. 8 was the mixed-model p = 0.00147 printed with three decimals, under a caption that said “publications as the unit” | primary test defined (mixed model on normal scores, publication intercept): p = 0.0015; adjusted 0.0014; BH q = 0.018; publication medians 0.0055; permutation 0.016. All in SI Table S24; Fig. 8 carries no p-value | **resolved** |
| C10 | The label “unmodified” combined 511 materials without a statement and 107 stated unmodified | three-way label; the two unmodified groups do not differ (7.7 vs 9.1, p = 0.80). Against stated-unmodified only: mixed p = 0.008, publication medians 0.07, permutation 0.22. The token rules were tested (`tests/test_spandb_material_label.py`); the labels were **not** validated against the articles | **partly resolved**; manual validation **open** |
| C11 | 7.6 and 7.4 points | both are medians over publications: 7.6 for the capacity scale, 7.4 for the capacity. Over pairs: 8.2 and 7.8 | **resolved** |
| C12 | SI tables shared numbers | 31 tables with unique numbers assigned by `build.py` in order of appearance; main-text references resolved from the same labels | **resolved** |
| C13 | Sensitivities of the earlier SI were run before the final rules | reference cycle (≥ 5, ≥ 20), overlap, window, fixed support, stated ambient and quality-flag sensitivities were all rerun with the final rules (SI Table S16). Results that were not rerun are labelled “stored” where they appear: cycle fits with the continuum model, text-retention sample, effective parameters by class, registration of rate tests (the last two were computed with the final rules on 2026-11-27) | **resolved** |
| C14 | “Active material left/lost” | replaced in title, abstract, text, axes, captions and SI by capacity scale, capacity-scale contraction or loss, and voltage translation. Parab et al. (O17) is used as the independent counterexample | **resolved** |
| C15 | Reference O06 and year of O22 | O06 = D. Kuai et al., ACS Energy Lett. 9, 810 (2024); O22 year 2025; O11/O12 in J. Energy Storage | **resolved** as given in the plan; no entry was verified against the publisher |
| C16 | First-cycle capacity basis | of the first-cycle curves, 110 are reported per mass of sulfur, 120 per SPAN, 74 unstated. Sulfur-reported subset: 1,795 mAh g_S⁻¹, 65% above 1,675 (110 cells, 62 publications). Converted subset: 1,909, 83%. The text uses the sulfur-reported subset; no coulombic efficiency is quoted. **New finding**: the ratio exists for 315 cells (152 publications), not 319 (153); the voltage changes for the 121 cells with both branches are +263 and +31 mV (269 was over 224 cells) | **resolved** |
| C17 | 48 tests | all 48 with p and q in SI Table S28; unknown metadata coded as missing | **resolved** |
| C18 | Clipped points in Fig. 8 | 19 series had been drawn at the axis edge (4 below −30, 15 above 60; range −66 to +182). The new axis is linear within ±10 and logarithmic beyond; nothing is clipped | **resolved** |
| C19 | Placeholders | funding, author contributions, ORCID, data DOI, license, AI tool versions and competing interests are marked “to be supplied by the authors”; nothing was invented | **open, authors** |

## 4. Priority analyses of the plan

| Analysis | Result | Status |
| --- | --- | --- |
| Registration: objective, support and rules verified in code | 80 points over 5–90% of Q_n; log grid of 241 values, 0.25–1.8; golden section; ≥ 70% overlap; rejection above 25 mV or within 2% of a bound; outlier rule 67%; x from the first reference point at or below the end voltage plus δ, without interpolation; x = 1 without a crossing | done |
| Practical identifiability | fixed-support s equals the original (95th percentile of the difference 0.025); 5% of s = 15.5 mV median; < 5 mV in 9 of 555; scaled condition number 2.8; interval width 0.011/0.023/0.053 for 3/5/10 mV; blocked cross-validation 12.8 vs 20.8 (shift only) vs 56.0 mV (scale only) | done |
| Stress tests | 30 scenarios × 8 cases: resistance, inactive fraction, kinetics, step potentials and slope, electrolyte transport, constructed scaling and shift, truncated discharge, raised cut-off, noise, capacity-axis error | done. A finite lithium inventory is **not** modelled; the truncated discharge is a labelled stand-in |
| Grid convergence of the solver | 0.04 / 0.22 / 0.86 mV (20 × 10 against 80 × 40) in three regimes | done. A residual or conservation audit of the solver was not added |
| Two-rate versus multi-rate fits, thresholds | see C06 | done |
| Publication-aware associations, common horizon | modifier contrast at 50 cycles 0.75 vs 3.09 (p = 0.001); at 100 and 200 cycles not detected; no difference in tests longer than 400 cycles. The claim in the text was tempered accordingly | done |
| Within/between sulfur content | within +3.0 (−0.6 to 6.6), p = 0.10; between +4.2 (2.2–6.1). The earlier “p = 0.04 inside publications” is withdrawn | done |
| Parab et al. as external check | the DOI is not in the corpus and no copy of the article was available; no registration was applied | **not done**; stated in the text as an external counterexample |
| Manual audit of the digitization | none | **not done**; stated in Methods, Limitations and the AI declaration. Flag-based sensitivity (191 series without flags): share 0.975; modifier contrast 3.1 vs 10.1 (p < 0.001) |
| Runtime benchmark against the solver | not run | **not done**; the text reports only the measured fit time (median 79 s) and claims no speed-up |
| Common-support V_mid and gap | not run | **not done**; stated in SI S6 |
| Noise or multi-start profiles for the rate fits; geometry intervals from literature bounds | not run | **not done**; the existing refits at f = 2 and 4 and at half and double loading remain the only geometry sensitivity |
| Cycle fits with the continuum model on the final selection | not rerun (stored set of all temperatures) | **not done**; used only for the method comparison of Fig. 6, with this limit stated in SI S4 |
| Text-retention sample with the three-way label | not rerun | stored, labelled as such |

## 5. Findings beyond the plan

1. **Rows counted as cells** in the table of rate tests with both branches (C07).
2. **Solver grid.** The earlier SI stated 40 × 20 volumes; the default of the code is 20 × 10, and 40 × 20 is used for the reference cases only. Corrected, with the convergence table.
3. **Misfit flag.** The flag is raised above 5 mV, not 15 mV, so all 128 fits carry it. Corrected.
4. **Loading quartiles.** Rank quartiles split six cells with the same loading of 1.00 mg cm⁻² between two groups. Groups are now defined by value (24/33/14/24 cells).
5. **Selection-case error.** 0.645 mV rounds to 0.65, not 0.64.
6. **Known-truth error of Z for the fixed-geometry surrogate** must be converted to the area of the simulated cell (13.5 Ω cm²); the unconverted value is 39.6.
7. **Sulfur-content slope is sensitive to leverage points.** 13 cells have V_mid below 1.9 V; one cell has a negative gap (branch labels suspect) and one has V_mid = 1.13 V (voltage reference suspect). Reported in SI S8.
8. **The number 444** (candidate series in the earlier Fig. 1) is not reproduced by any count; the funnel is now 551 → 332 → 273 → 263 → 125.
9. **Polymer or solid electrolytes.** The publication-median p is 0.031 in this revision (0.048 was quoted); the permutation p remains 0.33.
10. **Reference metadata.** One spelling in the plan (first author of N23) and four incomplete entries (O05, N06, N27, D01) are flagged in `reference_crosswalk.md`.

## 6. Text, figures and references

**Structure.** Title of the plan (13 words). Abstract 198 words, no citations. Unnumbered headings: Introduction (four paragraphs, 637 words), Methods (five subsections), Results and Discussion (six subsections), Conclusions (two paragraphs of prose). The derivation of the registration and the capacity balance are in the main Methods.

**Style check** (`check_style.py manuscript.md`): median sentence 20 words; 5.8% of sentences above 35 words; Flesch–Kincaid grade 12.0; “we” 4.9 per 1,000 words; boosters 0.8; hedges 1.9; figure references 5.0 per 1,000 (target 5.1–7.9); nominalizations 64.8 per 1,000 against a target of 61 (group median 64). The excess comes from the terms registration, publication, contraction, translation and polarization, which were kept for precision.

**Claims that were weakened or withdrawn relative to the earlier draft.**

- “Fade is loss of accessible active material” → capacity-scale contraction accounts for most of the observed loss in the accepted series; no attribution to an electrode.
- “The additional voltage loss is a polarization” → consistent with additional polarization or hysteresis at the level of the cell.
- “Charge curves confirm the fitted resistance” → directional consistency; different descriptors.
- “Most electrolyte effects act on a series resistance such as interphases” → withdrawn.
- “Modified SPAN loses active material three times more slowly” → association, strongest at short horizons, absent in tests longer than 400 cycles, not detected in the text-retention sample.
- “No electrolyte class shows an advantage” → no difference detected; intervals given; not a claim of equivalence.
- “Inside publications the slope with sulfur content is +3.0, p = 0.04” → not established inside publications.
- The pair in which tellurium lowers the step-2 potential by 195 mV, the He 2022 temperature example and the list of four “errors” were moved out of the main text; the corrections are in SI S9.
- Speed statements (“fits in one to two minutes” as an advantage, “hours with a conventional solver”) → removed; only the measured time is in the SI.

**Figures.** Eight main and ten SI figures are drawn from result files by scripts; no panel is an image of an earlier figure. Each was rendered and inspected. Widths are 6.75 in (3.25 in for S2 and S9), text 6–8.5 pt, Okabe–Ito colours with distinct markers and line styles. Example curves: Fig. 3a from Chen et al. 2019 (O20); Fig. 6a from doi 10.1021/acsami.9b09215; Fig. S3 from six publications listed in its caption. **Permissions for replotting digitized data were not checked.**

**References.** 48 in the manuscript and 13 in the SI, numbered by first appearance by `build.py`; no O/N key remains in the outputs. All metadata come from the plan, except D01 and the DOIs in SI tables, which come from the database records. Not cited: N15, N18, N20, N29, N30, O23, O24 (N28, N31–N33 were not entered). Entries with “et al.” in the plan keep it and are marked for completion: O04, O11, O12, O15, O20–O30, N08, N29. **No DOI–title–author–year combination was verified against a publisher record.**

## 7. Outstanding issues, by owner

**Authors (information that only they have).**

1. Search sources, terms and dates of the corpus; inclusion and deduplication rules as applied.
2. Author list, affiliations, ORCID, funding, contributions, competing interests; tool names, versions and dates for the AI declaration.
3. The “revised” DOCX with 30 references: compare with this revision.
4. Complete author lists and missing volumes or pages in the references; verify every DOI, title and year.
5. Decision on the release of the database and the digitized curves; public archive with a persistent identifier, license, package lock file.
6. Permissions for the replotted example curves.

**Scientific work not done.**

7. Independent manual audit of a stratified sample of digitized curves (the plan suggests 60–100), including the sulfur basis of first-cycle curves and the modifier labels.
8. An external check of the registration against independent inventories (Parab et al. or another study with same-cell, same-current curves).
9. Comparison of the constants and equations of SI S2 with the original model article.
10. Check of the 16 formulation pairs against their source articles (electrolyte amount, loading, rate order).
11. Rerun of the cycle fits with the continuum model on the final selection; text-retention sample with the three-way label.
12. Common-support V_mid and gap; noise and multi-start profiles of the rate fits; runtime benchmark (only if speed is to be claimed).
13. Review of the whole text, denominators and figures by a second person before it goes to Prof. Balbuena.

**Known limits of this revision.**

14. The locked test set does not reach the highest transport loads of the trained domain.
15. The stress tests use the continuum model itself for the reference curves; a finite lithium inventory and a changing anode are outside it.
16. The applicability criteria were defined on the first 47 cells of the same database.
17. The digitized example of Fig. 6a was chosen for clarity among the series with a small remainder; it is an illustration.

## 8. Deliverables

| Deliverable | Where |
| --- | --- |
| Revised manuscript and Supporting Information | `manuscript.md`, `supporting_information.md` (built from `src/`); working document with two tabs, https://claude.ai/artifact/Wu69bzYpECFETBkkCHJwMK (the draft of 2026-11-28 is a separate document and was not changed) |
| Word versions | `LiSPAN_JES_manuscript_revised.docx`, `LiSPAN_JES_supporting_information_revised.docx`, written by `make_docx.py`. Equations are Word equation objects; they could not be previewed in this environment and should be checked in Word |
| Figures | `figures/fig1 … fig8`, `figS1 … figS10` as PDF and 600 dpi PNG; scripts `make_figures.py`, `make_si_figures.py` |
| Audit, checklist, manifest, crosswalk | `REVISION_AUDIT.md`, `RELEASE_CHECKLIST.md`, `results_manifest.json`, `reference_crosswalk.md` |
| Analyses and frozen results | `analysis/a1 … a6`, `results/` |

In the working document the equations were set as formula blocks after the import of the Word file; inline code formatting inside table cells was dropped by the import (the text is kept).

## 9. Second revision (2026-12-20)

**Inputs.** The authors' edited Word files of the first revision (`LiSPAN_JES_Edited.docx`, `LiSPAN_JES_SI_Edited.docx`) and a list of suggested corrections to the repository (`JES_LiSPAN_Repo_Fixes.md`). Each suggestion was checked against the code and the result files before it was applied. The edited text was carried into `src/manuscript_src.md` and `src/si_src.md`; where an edited sentence disagreed with a result or with a source, it was corrected and the correction is listed in 9.2.

### 9.1 Code and results

| ID | Finding | Change | Effect |
| --- | --- | --- | --- |
| R01 | `a4_fv_tests.py` computed the transport load Θ with the Li₂S volume fraction (1e-5) as porosity and an extra factor 1e-3, and recorded current densities 1000 times too small. `a4_stress_rows.csv` was written by no script | Θ from `geometry.transport_load`; current in A m⁻² with an assertion; `write_stress_rows()` and `--rows-only` | Metadata only: Θ of the three grid cases 0.00014, 0.0041 and 0.024 A m⁻¹; current densities 3, 30 and 84 A m⁻²; expected ohmic drop of the stress rows, now equal to δ for the resistance cases (30.15 and 60.3 mV). Simulated voltages, s, δ, misfits and grid errors are identical (field-by-field comparison with the stored file) |
| R02 | Registration series were keyed by labels that could in principle collide (same test and current with two mass bases) | stable `series_id` = cell, test, current, mass basis; readable label `test@current`, with `#basis` only when needed; uniqueness checks; four new unit tests | No collision occurs in the data; every registration result is unchanged; new identifier columns in the result files |
| R03 | Electrolyte class contrasts counted 3 series (2 publications) without a reported electrolyte in the comparison group | class contrasts and the class predictors of the 48-test screen use known classes only; the inclusive contrast is kept as a sensitivity | Carbonate against other known classes: 5.2 vs 6.7% per 100 cycles (135 vs 125 series; 76 vs 63 publications), difference −1.5 (−5.9 to +3.3) points, p = 0.38 on publication medians, mixed model 0.87, permutation 0.70 (was 6.9%, −1.7, p = 0.31, 0.44, 0.58). Polymer or solid: publication medians p = 0.031 as before, mixed model 0.11. In the screen, the three class predictors are now tested on 260 series (carbonate on the capacity scale: p 0.44 → 0.87); the q-values of the other predictors shift by at most 0.08 through the correction for 48 tests, and the seven tests with q < 0.1 are the same as before (modifier q = 0.018, reference cycle q = 0.035) |
| R04 | Four of the 14 controls of the modified–control pairs carry no statement about modification (label “not reported”) | open symbols in Fig. 8b; Table S28 lists the control label, the current and mass basis of both cells and the cycles of each pair; result with explicit controls only | 10 pairs from 7 publications: 7 of 7 publication medians positive, median 8.9 points of s, sign test p = 0.016; 8 of 10 pairs positive. Three pairs have no recorded current in either cell; two compare different mass bases (S+Se or S+Te against S) |
| R05 | Results of Figs. 4a, 4b and 5b could depend on flagged fits | `analysis/a7_flag_sensitivity.py`, Table S20 | Fig. 4a: ρ 0.79 (27 cells) → 0.77 (23) → 0.76 (16). Fig. 4b: 16 pairs (13 beyond 2 s.d.) → 7 (6) → 2. Fig. 5b, dilute ether against carbonate in U₀,₁: +47 mV (14 to 80, 49 cells) → +30 mV (3 to 58, p = 0.03, 29 cells) → +21 mV (−33 to 76, p = 0.44, 15 cells). The ether effect weakens without flagged fits; the text says so |
| R06 | The capacity-balance share depends on how series are aggregated | four aggregations recorded by `a2_registration.py` | median over 125 series 0.968; over the 94 series with a recorded current 0.970; median of 74 publication medians 0.974; ratio of sums 0.920 |
| R07 | Inputs of the reproduction were not fingerprinted | `check_inputs.py` and `inputs_sha256.json` (13 inputs, package versions) | 13 inputs found, none different |
| R08 | Word tables split words inside narrow columns; a caption could end a page without its table | column widths from the page width and the longest word (`make_si_tables.py`); 8-pt table text, 0.05-inch cell margins, automatic layout and keep-with-next (`make_docx.py`); table properties in schema order | No split words in the LibreOffice rendering of the 33 SI tables; check in Word |
| R09 | SI references were written as one paragraph | one paragraph per reference (`build.py`) | layout only |

### 9.2 Text

The authors' edits were kept, including the new abstract (182 words), the introduction, the conclusions, the removal of the header note and of the keyword line, the AI declaration and the data-availability statement. Corrections made while carrying them over:

- The abstract and introduction state that covalent bonding “does not prevent” sulfur dissolution and lithium consumption; Simanjuntak et al. “reported transport limitations in thicker electrodes”; Parab et al. showed “significant losses at the lithium anode while the cathode morphology is largely retained”.
- The objective sentence of the introduction, removed in the edit, was restored, and so was the caveat on the selection of the modified–control pairs.
- The surrogate accuracy: the locked mean is 1.96 mV, which meets the first part of the target; seven of 60 cases exceed 5 mV, so the target as a whole is not met.
- The applicability funnel: 33 of the 88 cells with a scored interpolation pass (37.5%).
- The capacity balance: the 94-series and publication-weighted shares (97% each) were added next to the 125-series value.
- The electrolyte classes: the numbers of R03, with the inclusive result (6.9%, p = 0.31) as a sensitivity.
- The pairs: the explicit-control result of R04 and the open symbols of Fig. 8b.
- The flag sensitivities of R05 after the statements on Figs. 4a, 4b and 5b.
- Mesh convergence “up to a transport load of 0.024 A m⁻¹” (R01).
- SI: paragraph on the four controls without a statement, paragraph on the Wang 2024 pair at 200 mA g⁻¹, the scripts `a7_flag_sensitivity.py` and `check_inputs.py`, and Table S32 with the changes of this revision.

`references.json`: 19 entries were completed from the authors' bibliographic check; the earlier text of each is kept under `previous_text_2026-12-18`. Two DOIs were confirmed on the publisher's pages (N03, N12). The others could not be opened from this environment (Wiley, Elsevier, ACS) and remain **unverified**.

### 9.3 Checks run

| Step | Result |
| --- | --- |
| `report/explore/explore_spandb.py` | 41 s; changes only in the carbonate share contrast and the class tests of the screen; the modifier q-value stays 0.018 |
| `a2_registration.py`, `a3_statistics.py`, `a4_fv_tests.py`, `a7_flag_sensitivity.py` | 73, 112 and 296 s for the first three; only the changes of 9.1 |
| Figures | only Fig. 8 and Fig. S7 changed (pixel comparison); all other figure files are those of the first revision |
| `make_si_tables.py`, `build.py`, `make_manifest.py` | 149 headline strings, all found, each in exactly one section of `manuscript.md`; 48 references in the manuscript, 14 in the SI |
| `check_inputs.py` | 13 found, 0 missing, 0 different |
| `pytest tests/test_explore_register.py` | 8 passed (4 new) |
| `pytest tests` (this environment) | 357 passed; 18 modules not collected because `pybamm` and `h5py` are not installed here; none of them imports the changed code |
| `git diff --check` | clean |
| Style check (`check_style.py manuscript.md`) | median sentence 18 words; 5% of sentences above 35 words; Flesch–Kincaid grade 11.9; nominalizations 64.1 per 1,000 words (target ≤ 61); “we” 7.1 per 1,000 (target 2.6–5.8; 4.9 in the first revision). The higher use of “we” comes from the authors' edits and was left as written |
| Word | both files rebuilt; 33 SI tables with repeated header rows; no unresolved `{{` placeholder; pages rendered and inspected in LibreOffice |
| Working document | both tabs of the document of Section 8 (same link) re-imported from the plain Word versions (`make_docx.py --plain`); equations set again as formula blocks; inline code formatting inside table cells is dropped by the import (23 cells, text kept) |

### 9.4 Open items added by this revision

1. **Visual check by a second researcher** (Methods, SI S1, AI declaration): record how many curves were compared, how they were chosen and what was corrected, or keep the statement qualitative as it is now.
2. **Four controls without a statement** (Konarov 2017, Wu 2023, Zuo 2023, Hao 2025): confirm in the articles that they are the unmodified base materials.
3. **Wang 2024, 200 mA g⁻¹**: the digitized cycle-200 discharge of the selenium-modified cell ends at 184 mAh g⁻¹, the article states 322 mAh g⁻¹; check the digitization against the source figure.
4. **References**: verify the 19 completed entries against the publisher records; initials of P. Balbuena (O27 has “P. Balbuena”, N09 “P. B. Balbuena”); first author of N23 (“Dechentz”, possibly “Dechent”).
5. **AI declaration**: tool versions and dates.
6. **Keywords**: removed from the manuscript as in the edit; to be entered in the submission system.
7. **Data availability** cites frozen result files in the repository: requires the push of this revision and an archived release with a DOI.

The items of Section 7 remain open unless listed as resolved above.
