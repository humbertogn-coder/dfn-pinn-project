# Release checklist: Li–SPAN manuscript for JES

State on 2026-12-20 (second revision, from the authors' edited Word files). `[x]` = done and recorded in `REVISION_AUDIT.md` (Section 9 for the second revision); `[ ]` = open. The submission itself is a decision of the authors.

## Text

- [x] Title of the plan; abstract of 182 words without citations (authors' edit).
- [ ] Keywords removed from the manuscript as in the authors' edit; enter them in the submission system.
- [x] Unnumbered main headings (Introduction, Methods, Results and Discussion, Conclusions); no “Section 3.x” in the main text.
- [x] Operational terminology throughout (capacity scale, voltage translation, applicability criteria, nominal ambient or temperature not reported, fixed-geometry and geometry-dependent surrogate, effective parameters).
- [x] Registration derived in the main Methods, with the capacity balance, its remainder and its limits.
- [x] Conclusions in two paragraphs of prose; no new result in them.
- [x] Style check with the group's tool; one metric slightly outside its target (nominalizations), reported in the audit.
- [x] Edits of the authors (2026-12-18) carried into the sources, with the corrections listed in Section 9.2 of the audit.
- [ ] Reading of the whole text by Carlos and one co-author; then by Prof. Balbuena.

## Numbers

- [x] 149 headline strings checked by `make_manifest.py` against the result files; each found in exactly one section of the manuscript.
- [x] SI tables written from the result files by `make_si_tables.py`.
- [x] Consistency items C01–C18 resolved or disclosed; C19 open (placeholders).
- [x] Second revision R01–R09: units of the transport load in the solver tests, stable series identifiers, class contrasts without the unknown class, explicit-control pairs, flag sensitivity, aggregations of the balance, input fingerprints.
- [x] Inputs of the reproduction match their recorded checksums (`check_inputs.py`).
- [ ] Second-person check of denominators in text, tables and figures.

## Figures

- [x] Eight main and ten SI figures drawn by scripts from result files; PDF and 600 dpi PNG; each rendered and inspected.
- [x] No clipped values; one orientation for the pairs; test sets distinguished by symbol.
- [ ] Check at final journal size after typesetting; file formats required by ECS at submission.
- [ ] Permissions for the replotted example curves (Figs. 3a, 6a, S3).
- [ ] Word versions opened in Word: equations, table widths and page breaks.

## References

- [x] Sequential numbers in order of first appearance; crosswalk with keys and DOIs (`reference_crosswalk.md`).
- [x] O06 first author corrected; O22 year 2025; O11 and O12 in J. Energy Storage.
- [x] Author lists, volumes and pages completed from the authors' bibliographic check (19 entries; earlier text kept in `references.json`).
- [ ] Initials of P. Balbuena (O27 against N09); first author of N23 (“Dechentz” or “Dechent”).
- [ ] Verification of every DOI, title, author list and year against the publisher record by a person.

## Data, code and declarations

- [x] Scripts, frozen result files, manifest and commands listed in SI S10 and in the audit.
- [x] Unit tests of the fit tool, selection rules, labels, registration and geometry pass; registration tests 8 of 8 (4 new). In the cloud environment 357 tests pass; 18 modules need `pybamm` or `h5py` and were not collected there.
- [ ] Search sources, terms and dates of the corpus (SI S1).
- [ ] Public, versioned archive with a persistent identifier; license; package lock file; clean-environment run of the whole pipeline.
- [ ] The data-availability statement cites the frozen result files of the repository: push this revision before submission.
- [ ] Decision and permissions for the release of the database tables and digitized curves.
- [ ] Authors, affiliations, ORCID, funding, contributions, competing interests.
- [x] AI declaration names the tools (Claude, ChatGPT) and their roles (authors' edit).
- [ ] Tool versions and dates; statement of what the authors verified.
- [ ] Visual check by a second researcher: number of curves, selection and corrections, or keep it qualitative.
- [ ] Current ECS author instructions checked on the day of submission.

## Scientific items still open

- [ ] Independent manual audit of a stratified sample of digitized curves.
- [ ] External check of the registration against independent sulfur and lithium inventories.
- [ ] Comparison of the model constants and equations with the original model article.
- [ ] Check of the 16 formulation pairs against their source articles.
- [ ] Check of the four controls without a statement about modification (Konarov 2017, Wu 2023, Zuo 2023, Hao 2025) and of the Wang 2024 curve at 200 mA g⁻¹ against the articles.
- [ ] Cycle fits with the continuum model rerun on the final selection.
- [ ] Runtime benchmark against the solver (needed only if computing speed is to be claimed).
