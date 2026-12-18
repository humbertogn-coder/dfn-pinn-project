# Is "carbonate keeps its active sulfur" robust? (2026-11-27)

**Claim tested** (`docs/SPANDB_CYCLES.md`, 2026-11-21, and the cycling deck of 2026-11-26): per 100 cycles, cells
in carbonate electrolyte lose 1.0 % of their active sulfur and cells in the other electrolytes 5.4 %
(42 series, Mann-Whitney p = 0.007).

**Verdict: not robust. The claim is withdrawn.** It holds inside the 42 series that the network could
analyse, but it disappears in the full database (263 room-temperature series, 124 papers; 284 series and 132
papers with every temperature) analysed with a model-free method that
gives the same numbers as the network on the common cycles. Within papers that test both, carbonate is usually the
worse electrolyte. What replaces it is at the end of this note.

Script: `report/explore/robustness_cycles.py` (7 min). Numbers: `report/explore/robustness_cycles.json`.
Figures: `report/explore/figures/rob_*.png`. Table: `report/explore/tables/cycling_model_free_ref10.csv`.

## A. Replication and inference with papers as the unit

The 42 series come from 40 cells and **28** papers (the deck said 29: one paper has a series in each group).

| Test of the difference in active-sulfur loss | Result |
|---|---|
| Medians, carbonate vs other | 1.0 vs 5.4 % per 100 cycles (23 vs 19 series) |
| Mann-Whitney by series | p = 0.007 |
| Mann-Whitney on per-paper medians (17 vs 12) | p = 0.049 |
| Electrolyte label permuted between papers | p = 0.035 |
| Difference of medians, papers resampled | 4.4 (95 % interval 0.3 to 10.9) |
| Leave one paper out | p between 0.002 and 0.020 |
| Measured capacity loss, same series | 3.6 vs 7.4 % per 100 cycles, p = 0.12 (0.22 by paper) |
| Extra voltage loss, same series | 10 vs 28 mV per 100 cycles, p = 0.35 (0.74 by paper) |

With papers as the unit the evidence is already weak (p about 0.04-0.05), and the measured capacity does not show a
significant difference.

## B. Covariates and analysis choices (inside the 42 series)

Group medians of the possible confounders are similar: span 198 vs 245 cycles, reference cycle 10 vs 15, model rate
0.44 vs 0.43 C, loading 0.91 vs 1.39 mg S/cm2, sulfur content 0.44 vs 0.42.

Mixed models (normal scores of the loss, random effect per paper) keep the carbonate effect whatever covariate is
added: beta -0.67 to -0.93, p 0.006-0.024 (span, reference cycle, model rate, loading, sulfur content, doping, and
all together). **Covariates do not explain the difference.**

Analysis choices do change it:

| Choice | Carbonate vs other | p (series) | p (papers) |
|---|---|---|---|
| Misfit limit 15 mV | 1.9 vs 6.0 (9 vs 9) | 0.11 | 0.12 |
| Misfit limit 20 mV | 0.8 vs 5.7 | 0.003 | 0.011 |
| Misfit limit 25 mV (used) | 1.0 vs 5.4 | 0.007 | 0.049 |
| Misfit limit 30 mV | 1.0 vs 5.4 | 0.020 | 0.085 |
| Misfit limit 40 mV | 1.0 vs 5.4 | 0.040 | 0.22 |
| No misfit limit | 1.6 vs 5.9 | 0.027 | 0.090 |
| Span of at least 100 cycles (25 mV) | 2.4 vs 5.4 (15 vs 15) | 0.097 | 0.38 |
| Reference from cycle 10 on | 2.5 vs 5.4 | 0.062 | 0.060 |
| Loss 100 cycles after the reference | 2.2 vs 3.3 (15 vs 15) | 0.65 | 0.92 |
| Loss 200 cycles after the reference | 4.4 vs 3.7 (11 vs 11) | 1.0 | 1.0 |
| Only cells with a "described" rate fit | 1.0 vs 5.7 (15 vs 8) | 0.019 | 0.029 |

The difference comes from the short series: six of the 23 carbonate series have a negative loss (the capacity is
still rising; spans of 90-200 cycles). At a fixed distance of 100 or 200 cycles from the reference there is no
difference.

## C. A model-free version of the cycle analysis

`datasets.register` matches each cycle on the reference curve of the same cell with a stretch of the capacity axis
`s` (active material left) and a uniform voltage loss. No network and no rate fit are needed.

- **Against the network, same 116 described cycles (45 cells)**: active material r = 0.955 (median absolute
  difference 0.007, 90th percentile 0.039); voltage loss r = 0.978 (3.7 mV, 29 mV). Median misfit 9.5 mV
  (network 16.6 mV).
- **Against the truth, 54 simulated aged cells** (`register_known_truth.py`; 3 geometries x 3 chemistries x 2
  currents; 60-90 % of the material left, resistance grown by 10-60 Ohm cm2): `s` within 0.010 of the truth. The
  registered voltage loss is 1.05-2.7 times the resistance part (median 1.26): it also contains the kinetic cost of
  the same current on less active material, which the network separates. The state with a kinetic loss and no
  resistance growth (75 % of the material, k0_1 x 0.5) gives `s` = 0.75-0.81 and 16-55 mV of voltage loss.
- **Same subset, model-free**: in the series of the network set the registration reproduces the difference
  (0.1 vs 5.5 % per 100 cycles, p = 0.007 by series). The method is not the reason for what follows; the subset is.

Figure `rob_register_vs_network.png`.

## D. Every cycling series of SPAN-DB

All numbers of parts D and E use the cycling tests at **room temperature** only (15-35 degC, or no stated
temperature; rule of `docs/SPANDB_EXPLORATION.md` 3.13). The version with every temperature is at the end of this
part and gives the same answer.

SPAN-DB has 444 room-temperature cycling series with at least two cycles after the first (481 with every
temperature). The network set is 42 of them, because it needs a rate test and cycles that the network describes.

Reference = first cycle >= 10 (the first cycles change the shape of the curve, `docs/SPANDB_EXPLORATION.md` 3.2):
263 series with a span of 20 cycles or more, 243 cells, **124 papers**.

| Per 100 cycles | Carbonate (135 series, 76 papers) | Other (128 series, 64 papers) | p (series) | p (papers) | p (labels permuted) |
|---|---|---|---|---|---|
| Active material lost | 5.2 % | 6.9 % | 0.34 | 0.31 | 0.58 |
| Capacity lost | 7.1 % | 7.4 % | 0.36 | 0.47 | 0.89 |
| Extra voltage loss | 43 mV | 42 mV | 0.76 | 0.76 | 0.84 |

The 95 % interval of the difference of medians (papers resampled) is -3.3 to +6.0 % per 100 cycles.

| Subset (active material lost) | Carbonate vs other | p (series) | p (papers) |
|---|---|---|---|
| Liquid electrolytes only (107 series, 53 papers) | 5.2 vs 5.4 | 0.74 | 0.77 |
| Liquid, lithium-metal anode | 5.1 vs 5.0 | 1.0 | 0.85 |
| Carbonate vs dilute ether (49 series, 27 papers) | 5.2 vs 6.7 | 0.82 | 0.58 |
| Carbonate vs LHCE / HCE / fluorinated (41 series, 22 papers) | 5.2 vs 5.4 | 0.54 | 0.64 |
| Span of at least 100 cycles | 4.7 vs 4.4 | 0.68 | 1.0 |
| Loss 50 cycles after the reference | 1.5 vs 2.0 | 0.74 | 0.64 |
| Loss 100 cycles after the reference | 3.7 vs 4.1 | 0.68 | 0.95 |
| Loss 200 cycles after the reference | 5.0 vs 3.7 | 0.85 | 0.72 |
| Carbonate vs polymer / solid (18 series, 10 papers) | 5.2 vs 9.7 | 0.038 | 0.048 |

Mixed models (normal scores, random effect per paper): carbonate beta -0.11, p = 0.44; with the span and the
reference cycle beta -0.08, p = 0.56; with a dopant or additive in the SPAN, loading or current added p = 0.44-0.67
(material label of 2026-11-28, `docs/SPANDB_EXPLORATION.md` 3.14).

Medians by class (active material lost per 100 cycles; series, papers): carbonate 5.2 (135, 76), dilute ether 6.7
(49, 27), LHCE 6.3 (32, 14), HCE 5.5 (6, 6), other liquid 5.2 (17, 10), fluorinated 1.1 (3, 2), polymer / solid 9.7
(18, 10).

Other reference cycles give the same answer: reference from cycle 2 (282 series, 135 papers) 2.1 vs 3.7, p = 0.10
/ 0.24, liquids only p = 0.33 / 0.68; from cycle 5 (267 series) 5.8 vs 5.3, p = 0.84 / 0.39; from cycle 20 (227
series, 109 papers) 7.0 vs 8.0, p = 0.19 / 0.15, liquids only p = 0.46 / 0.37.

**Polymer and solid electrolytes.** They lose more in every version (9.7 vs 5.2 with the reference at cycle 10;
8.5 vs 2.1 at cycle 2; 14.2 vs 7.0 at cycle 20), with p = 0.03-0.05 by paper but p = 0.18-0.44 when the labels are
permuted between papers (8-12 papers). With every temperature the difference was larger (11.7 vs 5.8, 27 series, 16
papers, p = 0.004 by paper): one third of the cycling tests of these cells are at 40-100 degC (mostly 60 degC),
which are not comparable with room-temperature tests. Weak evidence.

**Selection.** With the reference at cycle 2, the series inside the network set show 0.1 vs 5.1 (38 series;
p = 0.011 by series, 0.13 by paper); the 244 series outside it show 2.5 vs 3.6 (p = 0.24 / 0.50). The 42 series are
not representative of the database.

**With every temperature** (284 series, 132 papers, reference from cycle 10): 5.8 vs 7.2, p = 0.30 by series and
0.18 by paper; liquids only 5.8 vs 5.4, p = 0.81 / 0.88. The verdict does not depend on the temperature rule.

Figure `rob_carbonate.png`.

## E. Same paper, carbonate and another liquid electrolyte

13 papers cycle cells in carbonate and in another liquid electrolyte at room temperature. In **10 of 13** the
carbonate cell loses *more* active material (median difference 9 % per 100 cycles; sign test p = 0.09, Wilcoxon
p = 0.15). In electrolyte papers carbonate is the baseline that the new electrolyte has to beat; in material papers
it is the standard electrolyte of the best cell. The role of a cell in its paper is confounded with the electrolyte
class, in opposite directions within and across papers. Figure `rob_within_paper.png`.

## F. Retention reported in the text of the papers

A third sample that does not use digitized curves: 188 reported retention values, 158 cells, 63 papers (median 200
cycles, 81 % retention; every temperature, because the retention values are not linked to a test). Compound
capacity loss per 100 cycles: carbonate 8.7 % (74 cells, 35 papers) vs other 13.6 % (84 cells, 35 papers),
p = 0.063 by cell and 0.090 by paper; liquids only 8.7 vs 11.7, p = 0.13 / 0.23; with the length of the test in a
mixed model, carbonate beta -0.06, p = 0.66.

## What can be said instead

1. **Across papers no class of liquid electrolyte keeps the active material better** (263 series, 124 papers at
   room temperature; the interval of the difference of medians is -3.3 to +6.0 % per 100 cycles, so a difference
   of the claimed size would have been seen).
2. **Polymer and solid electrolytes may lose more** (9.7 vs 5.2 % per 100 cycles; p = 0.048 by paper, 0.32 with
   the labels permuted between papers; 10 papers). Weak evidence.
3. **Within a paper the electrolyte matters a lot**: the better of two electrolytes on the same electrode keeps
   23 points more capacity at the last common cycle, all of it as active material (13 papers;
   `docs/SPANDB_EXPLORATION.md` 3.8).
4. **Capacity fade is loss of active material** (share 0.97), in every electrolyte class.
5. **The cycle analysis does not need the network.** A model-free registration gives the same numbers on six
   times more series. For cycling, the network adds the separation of resistance growth from the kinetic cost of
   losing material, and the link to the chemistry of the rate fit.

## Lessons for the paper

- Use papers as the unit of inference from the start (the series-level p of 0.007 was 0.035-0.049 by paper).
- Fix the hypotheses before looking, and separate the primary tests from exploration.
- Check any result of the network set against the full database with the model-free numbers.
- Rates per 100 cycles depend on the length of the test and on the reference cycle; compare at matched windows.
- An electrolyte class is not a treatment: its meaning depends on the role of the cell in the paper.
