# Per-cycle fits of SPAN-DB cycling curves (network v5)

Requested 2026-11-20 by the advisor after the project presentation: analyse the discharge curves of several
cycles (voltage vs capacity) instead of only the rate-capability curves.  Status (2026-11-21): every cell with a v5
rate fit and a cycling series (77 cells), with the pilot on the "described" cells (docs/SPANDB_FITS.md) as a
subset; results are preliminary.

> **Correction, 2026-11-27.** The comparison "carbonate cells keep their active sulfur (1.0 vs 5.4 % per 100
> cycles, p = 0.007)" reported below is **not robust** and is withdrawn: it holds in the 42 series analysed here
> but not in the full database (263 room-temperature series, 124 papers, model-free analysis), and within papers
> carbonate is usually the worse electrolyte. See `docs/SPANDB_ROBUSTNESS.md`. The method, the known-truth test and
> the statement that capacity fade is mostly loss of active sulfur stand (`docs/SPANDB_EXPLORATION.md`, 3.1).
>
> **Temperature, 2026-11-27.** This analysis uses the rate fits of `spandb_v5_final` and was not rerun with the
> room-temperature rule (`docs/SPANDB_FITS.md`, last section). Five of the 86 series are tests at -20, 60 or 70 degC
> (Weret 2012 C1-C2, Jiang 2020 C4 and C6, Zhang 2021 C1); one of them is among the 42 series with a trend (Jiang
> 2020 C6, LHCE, -20 degC).

## Which curves the rate fits use (answer to the advisor's question)

No averaging.  Every curve is one digitized discharge as published.  Per cell (scripts/lispan_spandb_fit.py):
the rate-capability test, one curve per specific current (the lowest cycle number but never cycle 1, SPAN's
activation discharge), calibration on the slowest and the fastest current the network accepts, the other currents
predicted blind.  In 112 of the 141 fitted cells the paper does not say which cycle of the rate step it shows (one
representative curve per current); in the other 29 the published cycles (2-500) are used; 20 cells without a rate
test combine curves of several tests.

## Method

`scripts/lispan_spandb_cycles.py` (functions `cycle_fit`, `cycle_geometry`, `cycle_series`, `reference_and_changes`).

* **Series**: discharge curves of a `cycling` test, specific capacity, known specific current and cycle number,
  the capacity basis of the rate fit, same test and current, three or more cycles; partial curves dropped.
* **Fixed per cell** (from its v5 rate fit, `results/lispan/spandb_v5_final`): the chemistry inputs (dU0_2,
  dU0_3rel2, b_12, b_3, k0_1), the series resistance Z_CC and the model geometry (L, f, w_geo).
* **Free per cycle**: w_S (active-sulfur factor: capacity per gram of the original sulfur over the model
  capacity) and the common shift d.  With one current per cycle a shift d and an ohmic drop Z I are the same thing,
  so the polarization growth is reported as dV = -(d - d_ref) [mV] at the cycling current and, when the loading is
  reported, as dZ = dV / I_real [Ohm cm2].  |d| <= 0.5 V in these fits (`TwoCurveFit(..., d_bound=0.5)`; the rate
  fits keep 0.2 V).  Variant `+k0`: k0_1 free as well.
* **Model cell per cycle ("scaled")**: L kept, f = f_ref w_S / w_geo, so the model carries the real current density
  and the real active sulfur (only the porosity is too high: the inactive SPAN is removed from the volume).  The
  alternative "fixed" (rate-fit geometry kept) overstates the current density by w_geo / w_S and underestimates dV
  by a third (known-truth test below).
* **Cycle status** (`reference_and_changes`): `activation` (cycle 1), `outlier` (end capacity below 0.67 x that of a
  later cycle: a truncated or mislabelled digitized curve), `rate_edge` (w_S at the bound where the cycling current
  sits at the network's rate limit 0.08 / 3 C), `misfit` (> 25 mV, the rate fits' threshold), `transition` (a
  cycle >= 2 before the reference), `reference`, `described`.  **Reference** = the first cycle >= 2 that is
  described (SPAN's discharge voltage keeps rising for several cycles after the activation, a shape the model does
  not reproduce: cycle 2 misfits 30-60 mV in several carbonate cells while later cycles fit at 10-20 mV).
  Changes: w_rel = w_S / w_S,ref, dV, dZ, k0_rel.
* The statuses can be recomputed without refitting: `--rereference`.

Runs (git-ignored results):
* pilot: `python scripts/lispan_spandb_cycles.py --spandb <span_db> --described-only --mode scaled --workers 2`
  (29 cells, 21 min on 2 cores) -> `results/lispan/cycles/spandb_v5_cycles/`;
* all cells: the 29 pilot JSONs copied into `results/lispan/cycles/spandb_v5_cycles_all/` and the other 48 cells
  fitted there with `--cells ...` (33 min), then `--rereference --out results/lispan/cycles/spandb_v5_cycles_all`.
Analysis: `python report/cycles/analyze_cycles.py --mode scaled --run <run> --tag <tag>` -> `report/cycles/
cycles_<tag>.{json,csv}` and `report/cycles/figures/cyc_overview_<tag>.png`, `cyc_classes_<tag>.png`,
`cyc_examples_<tag>.png`, `cyc_known_truth.png` (tags `v5` = pilot, `v5_all` = all cells).  Trends per 100 cycles are
least-squares slopes over the reference and the described cycles, only for series spanning >= 20 cycles.

## Known-truth test

`scripts/lispan_cycle_known_truth.py` -> `results/lispan/cycles/known_truth_cycles.json` (35 min on 2 cores; the
thick 1 C jobs rerun after widening the d bound, see the file's `note`).  FV truth: v5 polyolefin cells thin
(30 um, f 2), coin_mid (67 um, f 3), thick (140 um, f 3); chemistries p0, litHao, litChen; 0.5 and 1 C; a fraction
1 - alpha of the SPAN inactive at constant porosity (c_S4,0, c_ref, a_SPAN0 x alpha), the real series resistance
growing 20 -> 30 / 50 / 80 Ohm cm2 (alpha 0.9 / 0.75 / 0.6), and one state with a kinetic loss (alpha 0.75, k0_1 x
0.5, no resistance growth).  One curve per state, fitted as the SPAN-DB cycles (chemistry fixed at the fresh values).

| variant | w_rel - alpha | dV / true dV | misfit | kinetic-loss state |
|---|---|---|---|---|
| fixed geometry | <= 0.002 | 0.62-0.67 | <= 2.1 mV | misfit 6.7-15 mV, dV -26..+26 |
| **scaled f (used)** | <= 0.004 | 0.93-0.99 | <= 2.2 mV | misfit 6.5-15 mV, dV +5..+40 |
| scaled f + k0 | <= 0.007 | 0.89-0.99 | <= 1.6 mV | **k0 x 0.47-0.50, w exact, misfit 0.1-1.5 mV** |
| scaled f, chemistry ~1 sd off | <= 0.013 | 0.92-1.04 | <= 3.9 mV | misfit 8-17 mV |
| same + k0 | <= 0.013 | 0.75-1.03 | <= 3.2 mV | k0 x 0.47-0.54 |

So: the active-sulfur loss and the polarization growth are recovered from a single curve per cycle; an error in
the cell's chemistry of about one network sd does not bias the *changes*; a kinetic loss is not hidden (the two-
parameter fit misfits by 6-15 mV and the `+k0` variant recovers it), and without a kinetic loss k0_1 moves by
< 10 % (< 4 % with the right chemistry).

## Results (2026-11-21)

**All cells with a v5 rate fit and a cycling series** (tag `v5_all`): 77 cells, 47 papers, 86 series, 370 curves.

* **Cycle statuses**: activation 58, reference 56, described 116, misfit 67, rate_edge 42, transition 17, error 12,
  outlier 2.  **Usable series** (a reference and >= 1 later described cycle): 47 (45 cells, 31 papers; 25 of them
  from cells whose rate fit is "described"); 116 later cycles described, median misfit 16.6 mV.  42 series span
  >= 20 cycles (trends).
* **Not usable** (39): no reference because every cycle sits at the network's rate edge (14; e.g. Qin 2024 at
  50 mA/g, Wang 2024 and Ma 2021 at 2-13.5 A/g) or misfits (12) or failed (4); a reference but no later described
  cycle (9).  Dilute ether is the class the model describes worst: 19 series, 5 usable (the rate fits: 14/31).
* **Activation (cycle 1 vs the reference)**, median: w_rel 1.43, measured capacity 1.34x, voltage 375 mV lower.
* **Capacity fade is mostly loss of active sulfur**: the measured retention follows w_S / w_S,ref; 55 of 116 points
  lie more than 0.03 below (part of the capacity also lost to polarization: an earlier cut-off).
* **Per class** (median slope per 100 cycles [q25, q75]; series (papers); figure `cyc_classes_v5_all.png`):

| class | series (papers) | active sulfur per 100 cycles | dV per 100 cycles |
|---|---|---|---|
| carbonate | 23 (17) | -1.0 % [-4.5, +1.1] | +10 mV [+2, +40] |
| dilute ether | 4 (3) | -9.2 % [-27, -3.7] | +65 mV [+6, +131] |
| LHCE | 5 (3) | -5.9 % [-12, -5.4] | +33 mV [+14, +36] |
| polymer / solid | 6 (4) | -3.3 % [-5.6, -1.9] | +21 mV [+10, +47] |
| other liquid | 3 (2) | -8.3 % | +28 mV |
| fluorinated | 1 (1) | -0.4 % | +2 mV |

* **Carbonate vs every other class** (Mann-Whitney): active-sulfur loss per 100 cycles -1.0 % (23 series) vs -5.4 %
  (19), p = 0.007; per paper (median of each paper's series) 17 vs 12 papers, -1.0 vs -4.6 %, p = 0.049.
  Polarization growth +10 vs +28 mV per 100 cycles, p = 0.35 (per paper p = 0.74): no difference.  Reading: SPAN in
  carbonate keeps its active sulfur (solid-solid conversion without dissolved polysulfides); in the other
  electrolytes it loses it several times faster, while the polarization grows similarly.  "Other" mixes four
  classes; dilute ether alone has 4 series.
* Carbonate cells often keep *gaining* voltage after the reference (negative dV; continuing activation, e.g. Chen
  2018 C1 -36 mV at 1000 cycles).  Largest losses: Wu 2023 C1 (dilute ether) 0.45 after 100 cycles, Yang 2018 C3
  (carbonate) 0.42 and +339 mV after 800, Wang 2024 C1 (carbonate) 0.46 after 200, Jiang 2020 C6 (LHCE) 0.53 after
  300; Shi 2022 C1/C2 +220/+286 mV at 100 cycles with no sulfur loss.
* **Kinetics**: 22 described cycles where the `+k0` variant lowers the misfit by >= 25 % with k0_1 moving > 10 %; on
  real data k0_1 often runs to its box edges, so k0_rel is a diagnostic, not a result.

**Pilot** (tag `v5`, cells whose rate fit is "described"): 29 cells, 23 papers, 33 series, 142 curves; 25 usable
series (24 cells, 20 papers), 62 later cycles described (median 15.5 mV), 23 series with a trend.  Activation w_rel
1.34, capacity 1.32x, voltage 362 mV lower.  Per class: carbonate 15 (13) -1.0 % / +12 mV; dilute ether 3 (2) -14.7 % /
+124 mV; LHCE 2 (1) -3.7 % / +18 mV; polymer / solid 2 (2) -4.1 % / +19 mV; other liquid 1 -8.3 % / +26 mV.  The
full set agrees with the pilot for carbonate and polymer / solid; LHCE moves from -3.7 to -5.9 % with three more
series (rate fits not "described").

## Limits and next steps

1. Only cells with a v5 rate fit (the chemistry is taken from it; for cells whose rate fit is not "described" the
   chemistry is less certain - shown as open symbols).  Of the 254 SPAN-DB cells with three or more cycles at one
   known current, 85 have a v5 rate fit (77 keep a series after the basis and partial-curve rules) and 169 have none;
   their chemistry would come from one current only.
2. The rate test and the cycling test are often different coin cells; the reference cycle absorbs the offset
   (w_S and d), but not a different shape (k0).
3. One curve per cycle cannot separate an ohmic growth from a uniform overpotential growth (both are dV); a cycling
   test with periodic rate checks would.
4. Cycling currents outside 0.08-3 C of the model (at the fitted w_S) cannot be fitted with v5.
5. Small classes: dilute ether 4 usable series, LHCE 5, polymer / solid 6.  The carbonate-vs-other difference in
   active-sulfur loss is the only class contrast that is significant.
6. Possible extensions: joint fit of a whole series with shared chemistry; cells without a rate test (chemistry from
   one current with the network sd as a prior); a check against the papers' capacity-vs-cycle plots.
