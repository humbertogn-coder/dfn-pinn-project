# Findings deck (2026-11-23, corrected 2026-11-27)

Claude Slides deck "Li–SPAN findings: network v5 and cycling": a short deck of seven findings in the TAMU format of
the group deck (cards "What / How we got it / What it means" beside each figure).

Deck: https://claude.ai/artifact/K988MENKKShCXVkV2Z6pZg (private until the owner shares it; exportable to PPTX/PDF
from the deck page). 12 slides: cover, overview, findings 1-7, summary, two appendix slides.

## What changed on 2026-11-27

The deck had three statements that the checks of `docs/SPANDB_ROBUSTNESS.md` and `docs/SPANDB_EXPLORATION.md`
withdrew. Every number now uses the room-temperature rule and lithium-reference cells (`results/lispan/spandb_v5_rt`,
`report/spandb/analysis_v5_rt`), and the cycling numbers come from the model-free analysis of every series.

| Slide | Before | Now |
|---|---|---|
| Overview | 141 cells fitted, 56 described; 47 cycling series | 128 fitted, 54 described (36 papers); 263 series (47 with the network) |
| Finding 1 | 97 vs 89 cells within 25 mV, 56 vs 52 described | 97 vs 89 on the same curves; 54 described with the room-temperature rule (notes) |
| Finding 2 | described 59 / 50 / 39 / 11 % by loading quartile; odds 0.30 | 62 / 48 / 46 / 12 % (95 cells); odds 0.34 per e-fold (0.17-0.69, p 0.003) |
| Finding 3 | ether +52 mV; polymer/solid +91 mV and +382 Ohm cm2 | "Ether raises the first step": +47 mV (p 0.005); polymer/solid **withdrawn** |
| Finding 4 | 7 same-electrode pairs | 6 pairs (He 2022 was a -10 degC test); charge curves agree in 9 of 10 testable pairs |
| Finding 5 | step 2 falls 0.25 mV per degC of synthesis temperature | "The SPAN itself sets the potential": midpoint +3.9 mV per wt % S (246 cells, 113 papers); the fitted trend is no longer significant (p 0.10) |
| Finding 6 | fade mostly sulfur; cycle 1 +34 %, -375 mV | share 0.97 (125 series, 74 papers); cycle 1 +32 %, -269 mV (model-free) |
| Finding 7 | "Carbonate keeps its active sulfur" (1.0 vs 5.4 %) | "Doped SPAN fades more slowly": 2.7 vs 7.9 % per 100 cycles (p 0.002); carbonate 5.2 vs 6.9 % (p 0.31): **withdrawn** |

**2026-11-28: label of the material.** `figures/f7_fade.png` and `figures/f5_sulfur_content.png` were rebuilt with the
corrected label (`docs/SPANDB_EXPLORATION.md` 3.14): "modified SPAN" (a dopant or another additive, 74 series) against
unmodified SPAN (189 series), 2.5 vs 7.9 % per 100 cycles (p 0.0015). The published deck still shows the earlier
figure and numbers (2.7 vs 7.9 %, "doped") until its slide of Finding 7 is updated.
| Summary | - | lines 2, 3, 5, 6, 7 and the next steps rewritten |
| Appendix 1 | SPAN-DB band from 141 cells | from the 128 cells (median 0.0023 A/m, 84 % below 0.006: unchanged) |

## Build the charts

```bash
python report/findings_deck/make_charts.py   # -> report/findings_deck/figures/*.png + numbers.json
```

Inputs: `report/spandb/analysis_v5_rt.{json,csv}`, `results/lispan/spandb_v5_rt/`,
`results/lispan/geometry/known_truth_v5_0.2+2.json`, `results/lispan/cycles/spandb_v5_cycles_all/`,
`results/lispan/cycles/known_truth_cycles.json`, `results/lispan_geo_runs/geo_v5_warm_s0/best_metrics.json`,
`configs/lispan_geo_design_v5.json`, `report/explore/{explore_spandb,robustness_cycles}.json`,
`report/explore/tables/{midpoint_all_tests,cycling_model_free_ref10}.csv`. No SPAN-DB access is needed.
The PNGs are byte-identical to the deck assets. `figures/f5_synthesis.png` and `figures/f7_carbonate.png` belong
to the first version and are kept for the record.

| Slide | Figure |
|---|---|
| Finding 1 | `f1_known_truth` |
| Finding 2 | `f2_loading` |
| Finding 3 | `f3_class_effects` |
| Finding 4 | `f4_pairs` (6 pairs) |
| Finding 5 | `f5_sulfur_content` |
| Finding 6 | `f6_cycle_example` (Chen 2019 C1) |
| Finding 7 | `f7_fade` (17 of 263 values beyond the axis are drawn at its edge) |
| Appendix 1 | `a1_theta` |
| Appendix 2 | `a2_cycles_truth` |
