# Cycling-analysis deck (2026-11-26, corrected 2026-11-27)

Claude Slides deck "Li–SPAN from published curves: cycling analysis", made for Dr. Balbuena's request
(analysis of several voltage–capacity cycles, and which curves are used). TAMU format and plain language
copied from the owner's AIMD/HAIR/kMC update deck. Network results with v5 (`geo_v5_warm_s0/best.pt`).

Deck: https://claude.ai/artifact/5LRrxCjRhZxoiTCN2g1wpy (private until the owner shares it; exportable to
PPTX/PDF from the deck page). 20 slides.

## What changed on 2026-11-27

- **Withdrawn**: "carbonate keeps its active sulfur" (old slides 2, 10, 11, 15). The slide "No electrolyte class
  is better" shows the first result (42 network series) beside every series (263, model-free) and says why it did
  not hold (`docs/SPANDB_ROBUSTNESS.md`).
- **Withdrawn**: "polymer / solid adds resistance" and "hotter synthesis lowers the second step" in the table of
  other results; the He 2022 pair in "Same electrode, new electrolyte" (rate test at -10 degC).
- **Room-temperature rule and lithium reference**: rate fits from `results/lispan/spandb_v5_rt` (54 described
  cells), model-free numbers from room-temperature tests (`docs/SPANDB_EXPLORATION.md` 3.13).
- **New slides**: cycle analysis without a model, doped SPAN, charge curves, sulfur content.
- Counts corrected: the 42 network series come from 28 papers (not 29).

## Build the charts

```bash
python report/cycles_deck/make_charts.py   # -> report/cycles_deck/figures/c*.png + numbers.json
```

Inputs: `report/cycles/cycles_v5_all.json`, `results/lispan/cycles/spandb_v5_cycles_all/`,
`results/lispan/cycles/known_truth_cycles.json`, `results/lispan/spandb_v5_rt/`,
`results/lispan/geometry/known_truth_v5_0.2+2.json`, `report/spandb/analysis_v5_rt.{json,csv}`,
`report/explore/{explore_spandb,robustness_cycles}.json`, `report/explore/tables/*.csv`. No SPAN-DB access is
needed. The PNGs are byte-identical to the deck assets. `figures/c6_capacity_vs_sulfur.png` and
`figures/c7_carbonate.png` belong to the version of 2026-11-26 and are kept for the record.

## Slides

| # | Slide | Figure / table | Source |
|---|-------|----------------|--------|
| 1 | Cover | – | – |
| 2 | New results (5 points) | – | SPANDB_EXPLORATION.md, SPANDB_ROBUSTNESS.md |
| 3 | Which curves are used? | Fig. 1 `c1_rate_example` (Chen 2019 C2) | spandb_v5_rt |
| 4 | Cycling curves in SPAN-DB | Fig. 2 `c2_cycling_raw` (Ma 2021 C1) | SPAN-DB; temperature rule |
| 5 | How each cycle is fitted | Fig. 3 `c3_cycle_fit_example` (Chen 2019 C1) | spandb_v5_cycles_all |
| 6 | Test with a known answer | Fig. 4 `c4_known_truth` | known_truth_cycles.json |
| 7 | Cycle analysis without a model | Fig. 5 `c10_register_vs_network` | tables/register_vs_network.csv |
| 8 | Which series could be used | Table 1 | cycles_v5_all.json summary; robustness_cycles.json |
| 9 | Changes over the cycles | Fig. 6 `c5_all_series` | cycles_v5_all.json; explore_spandb.json (first cycles) |
| 10 | Where the capacity goes | Fig. 7 `c6_capacity_vs_material` | tables/cycling_last_cycle.csv; capacity_fade, first_cycle |
| 11 | No electrolyte class is better | Fig. 8 `c7_network_vs_all` | robustness_cycles.json |
| 12 | Results by electrolyte | Table 2 | robustness_cycles.json, by_class (reference from cycle 10) |
| 13 | Doped SPAN fades more slowly | Fig. 9 `c12_doped` | fade_predictors; tables/cycling_pairs_within_paper.csv |

**2026-11-28: label of the material.** `c12_doped` and `c13_sulfur_content` were rebuilt with the corrected label
(`docs/SPANDB_EXPLORATION.md` 3.14): modified SPAN (74 series) against unmodified SPAN (189), 2.5 vs 7.9 % per 100
cycles; 14 pairs in 11 papers, the modified SPAN better in all 11. The published deck still shows the earlier figure
and numbers (2.7 vs 7.9 %, 11 pairs, 10 of 10 papers) until slide 13 is updated.
| 14 | A network that knows geometry | Fig. 10 `c8_geometry` | known_truth_v5_0.2+2.json; analysis_v5_rt.json |
| 15 | Same electrode, new electrolyte | Fig. 11 `c9_pairs` (6 pairs) | analysis_v5_rt.json D_pairs; charge_curves pairs |
| 16 | Charge curves confirm the fits | Fig. 12 `c11_charge_curves` | tables/cycling_branch_changes.csv, rate_test_branches.csv |
| 17 | More sulfur, higher potential | Fig. 13 `c13_sulfur_content` | tables/midpoint_all_tests.csv; midpoint_potential |
| 18 | Other results | Table 3 | analysis_v5_rt.{json,csv}; charge_curves; first_cycle |
| 19 | Conclusions | – | – |
| 20 | References [1]–[14] | – | SPAN-DB papers.csv, manuscript refs |

Notes on the figures: in Fig. 8 and Fig. 9 the values beyond the axis are drawn at its edge (17 of 263 series in
Fig. 8). In Fig. 12 (right) fitted resistances below 1 Ohm cm2 are drawn at 1 (5 cells) and one cell with a
non-positive charge-branch slope is not drawn; the rank correlations use every cell. In Fig. 13 two cells with a
midpoint below 1.62 V are outside the axes.

## References used on the slides

1. E. K. Simanjuntak et al., Electrochim. Acta 497, 144571 (2024) – Li–SPAN model.
2. M. Raissi, P. Perdikaris, G. E. Karniadakis, J. Comput. Phys. 378, 686 (2019) – PINNs.
3. Chen et al., Nat. Commun. (2019), doi:10.1038/s41467-019-08818-6 (`2019_Chen_088186`).
4. Ma et al., Chem. Eng. J. (2021), doi:10.1016/j.cej.2021.129410 (`2021_Ma_129410`).
5. Wu et al., ACS Appl. Energy Mater. (2023), doi:10.1021/acsaem.3c00815 (`2023_Wu_3c00815`).
6. Yang et al., Energy Storage Mater. (2018), doi:10.1016/j.ensm.2018.05.014 (`2018_Yang_05014`).
7. Shi et al., ACS Appl. Energy Mater. (2022), doi:10.1021/acsaem.2c00448 (`2022_Shi_2c00448`).
8. Chen et al., Electrochim. Acta (2018), doi:10.1016/j.electacta.2018.06.093 (`2018_Chen_06093`).
9. Chen et al., Angew. Chem. Int. Ed. (2024), doi:10.1002/anie.202422791 (`2024_Chen_202422791`).
10. He et al., ACS Energy Lett. (2022), doi:10.1021/acsenergylett.2c01093 (`2022_He_2c01093`) – named in the
    caption of Fig. 11 as the pair that is left out.
11. Guo et al., Chin. Chem. Lett. (2024), doi:10.1016/j.cclet.2023.108622 (`2023_Guo_108622`).
12. Qin et al., ACS Energy Lett. (2024), doi:10.1021/acsenergylett.4c00859 (`2024_Qin_4c00859`).
13. Wang et al., Chem. Eng. J. (2024), doi:10.1016/j.cej.2024.150300 (`2024_Wang_150300`).
14. Wang et al., Nat. Mater. 25, 791 (2026) – synthesis-temperature series (group paper).
