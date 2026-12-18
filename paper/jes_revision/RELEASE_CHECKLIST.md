# Release checklist: Li–SPAN manuscript for JES

State on 2026-12-18. `[x]` = done in this revision and recorded in `REVISION_AUDIT.md`; `[ ]` = open. The submission itself is a decision of the authors.

## Text

- [x] Title of the plan; abstract of 198 words without citations; keywords.
- [x] Unnumbered main headings (Introduction, Methods, Results and Discussion, Conclusions); no “Section 3.x” in the main text.
- [x] Operational terminology throughout (capacity scale, voltage translation, applicability criteria, nominal ambient or temperature not reported, fixed-geometry and geometry-dependent surrogate, effective parameters).
- [x] Registration derived in the main Methods, with the capacity balance, its remainder and its limits.
- [x] Conclusions in two paragraphs of prose; no new result in them.
- [x] Style check with the group's tool; one metric slightly outside its target (nominalizations), reported in the audit.
- [ ] Reading of the whole text by Carlos and one co-author; then by Prof. Balbuena.

## Numbers

- [x] 121 headline numbers checked by `make_manifest.py` against the result files and the manuscript.
- [x] SI tables written from the result files by `make_si_tables.py`.
- [x] Consistency items C01–C18 resolved or disclosed; C19 open (placeholders).
- [ ] Second-person check of denominators in text, tables and figures.

## Figures

- [x] Eight main and ten SI figures drawn by scripts from result files; PDF and 600 dpi PNG; each rendered and inspected.
- [x] No clipped values; one orientation for the pairs; test sets distinguished by symbol.
- [ ] Check at final journal size after typesetting; file formats required by ECS at submission.
- [ ] Permissions for the replotted example curves (Figs. 3a, 6a, S3).

## References

- [x] Sequential numbers in order of first appearance; crosswalk with keys and DOIs (`reference_crosswalk.md`).
- [x] O06 first author corrected; O22 year 2025; O11 and O12 in J. Energy Storage.
- [ ] Complete author lists where the plan gives “et al.” (O04, O11, O12, O15, O20–O30, N08).
- [ ] Missing volume, pages or article number: O05, N06, N27, D01; spelling of the first author of N23.
- [ ] Verification of every DOI, title, author list and year against the publisher record by a person.

## Data, code and declarations

- [x] Scripts, frozen result files, manifest and commands listed in SI S10 and in the audit.
- [x] Unit tests of the fit tool, selection rules, labels, registration and geometry pass (23 tests).
- [ ] Search sources, terms and dates of the corpus (SI S1).
- [ ] Public, versioned archive with a persistent identifier; license; package lock file; clean-environment run of the whole pipeline.
- [ ] Decision and permissions for the release of the database tables and digitized curves.
- [ ] Authors, affiliations, ORCID, funding, contributions, competing interests.
- [ ] AI declaration with tool names, versions and dates; statement of what the authors verified.
- [ ] Current ECS author instructions checked on the day of submission.

## Scientific items still open

- [ ] Independent manual audit of a stratified sample of digitized curves.
- [ ] External check of the registration against independent sulfur and lithium inventories.
- [ ] Comparison of the model constants and equations with the original model article.
- [ ] Check of the 16 formulation pairs against their source articles.
- [ ] Cycle fits with the continuum model rerun on the final selection.
- [ ] Runtime benchmark against the solver (needed only if computing speed is to be claimed).
