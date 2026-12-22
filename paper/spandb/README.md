# Test manuscript on SPAN-DB (2026-11-28)

> **Note (2026-12-22).** `manuscript.md` and `supporting_information.md` of this draft are no longer in the repository.
> The draft became the article in `paper/jes_revision/`; the figures and the script here are kept as a record.

A first full draft, written as an exercise at the owner's request: "Mining the published voltage curves of Li-SPAN
batteries with a physics-informed neural network and model-free curve registration", with Supporting Information.
It is a different paper from `paper/manuscript/` (the single-cell PINN paper of October 2026).

Working document (the version to edit; two tabs, Manuscript and Supporting Information; private until the owner shares
it; it downloads as Word or PDF): https://claude.ai/artifact/KNPRHm4YRhxJq388PGPsEt

| File | Content |
|---|---|
| `manuscript.md`, `supporting_information.md` | Markdown copies of the two tabs, exported 2026-11-28, with links to `figures/` |
| `make_figures.py` | Builds every figure from panels and tables that already exist; no new analysis, no SPAN-DB access |
| `figures/` | `fig1`-`fig8` (main text), `figS1`-`figS11` (SI), `figures.json` (sources of each figure) |
| `external/registration_schematic.png` | Schematic of the curve registration drawn by the owner for the group deck (Figure S5) |

    python report/findings_deck/make_charts.py && python report/cycles_deck/make_charts.py   # panels
    python paper/spandb/make_figures.py                                                      # figures

## Status of the draft

- Structure: abstract, introduction, methods (database, model, PINN, rate fits, cycle fits, curve registration,
  statistics), results in seven parts, limitations, eight conclusions. SI: ten sections, 14 tables, 11 figures.
- Vocabulary follows the owner's corrected group deck of 2026-11-28 (PINN, publications, curve registration,
  accessible active material, "physical interpretation" paragraphs).
- 75 numbers of the text were checked by script against `report/explore/*.json`, `report/spandb/analysis_v5_rt.*`
  and `report/cycles/cycles_v5_all.json`.
- **Placeholders**: journal and title; author contributions; funding; data-availability statement (the release of
  the digitized curves is pending approval); declaration of the use of AI.
- **References**: 1-5 and 12-22 come from the SPAN-DB metadata (first author, journal, year, DOI; author lists to
  complete). 7-11 were written from memory and are marked [verify]. The introduction still lacks references on PINNs
  for battery models and reviews of SPAN (no web search was available).
- **Figures** are assembled from the deck panels, so their labels still say "network", "paper" and "SPAN-DB";
  they should be redrawn for a submission.
- Nothing from Battery500 is used. Ref 19 (the group's Nature Materials paper) is cited only for the direction of
  the synthesis-temperature trend; the authors should confirm the citation.

## What changed in the project because of this draft

Listing the dopants behind "doped SPAN" showed that the label of the material was wrong for some cells
(`docs/SPANDB_EXPLORATION.md` 3.14). The rule was corrected (`report/spandb/analyze_spandb.dopant_of`, test
`tests/test_spandb_material_label.py`), the exploration and robustness scripts were rerun, and the result is now
"SPAN with a dopant or additive loses active material more slowly" (2.5 vs 7.9 % per 100 cycles, 74 vs 189 series,
11 of 11 papers) instead of "doped SPAN" (2.7 vs 7.9 %, 82 vs 181 series, 10 of 10 papers).
