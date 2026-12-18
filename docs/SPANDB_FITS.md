# Two-curve fits of the SPAN-DB cells (2026-10-30)

> **Notes of 2026-11-27** (`docs/SPANDB_EXPLORATION.md`). (1) **The current reference set is
> `results/lispan/spandb_v5_rt`** (section "Room-temperature rule" below): eleven of the 141 fitted cells had used a
> rate test that was not run at room temperature (-20, -10, 60 or 70 degC). The fit tool now prefers the
> room-temperature test, and cells without one are kept out of "described" and of the statistics. Five more fitted
> cells (the LGPS cells) have a Li-In alloy anode, so their voltage is about 0.6 V below the lithium scale and the
> fit cannot describe them; they are also left out (128 fitted, 54 described). The polymer/solid effects reported
> below rested on three described cells, one of them at 60 degC, and are withdrawn, as is "LGPS is never
> described". (2) The fitted Z agrees with the resistance seen in the charge curves (rank correlation 0.79 for
> described cells), but Z and k0_1 share the polarization and the fitted step potentials are discharge-branch
> parameters, not equilibrium potentials.

First run of the two-curve tool (docs/TWO_CURVE_TOOL.md) over every SPAN-DB cell with discharge curves at two or more
currents.  Network: `chem_v2_norar_s0` (0.1-1 C).  SPAN-DB snapshot: after batch 10 (38 articles, 415 cells, 1670
curves).  Refit with the wide-range network v4 on 2026-11-02: section "Network v4" below.

    python scripts/lispan_spandb_fit.py --spandb <span_db folder> --workers 2 --fv-check
    python scripts/lispan_spandb_fit.py --spandb <span_db> --network results/lispan_chem_runs/chem_v3_s1/final.pt \
        --out results/lispan/spandb_v3s1 --workers 2 --fv-check
    python scripts/lispan_spandb_fit.py --spandb <span_db> --summary-only          # rebuild summary.csv/json
    python report/spandb/make_spandb_figures.py --spandb <span_db>                 # figures + numbers.json

## Curve and pair choice

Rules in the script header.  The ones that came from failures of the first run (`results/lispan/spandb_run1/`, kept):

| rule | why (run 1 case) |
|---|---|
| cycle 1 is never used, unless every curve of the test is numbered 1 (per-step numbering) | SPAN's first discharge is an activation with a low plateau; Park 2023 C1/C2/C4 paired a first cycle with a 10th cycle: 83-156 mV |
| rate order: over the common capacity window the mean voltage must fall with current (25 mV tolerance); the worst violator (ties: the slowest) is dropped | the slowest step of a rate test often contains the activation (Li 2023 C1 0.1 C: 157 mV -> 10.6 mV without it; Chen 2024 C1/C2 0.1 C) |
| partial curves (points start beyond 15 % of the end capacity) are dropped when two complete curves remain | Qin 2024 0.05 A/g was digitized only in its tail (the rest hidden under other curves) |
| unreported capacity basis: taken equal to the current basis; both unreported: one unknown basis (w_S not comparable with the S content) | 7 cells were skipped in run 1 |
| fallback pair: the pair whose feasible w_S range is closest to the estimate (end capacity / 1200 mAh/g), widest first | run 1's widest pair pinned w_S far from the estimate (Wang 2024 C1: 72 mV -> 36 mV) |
| predictions scored only inside the network window (T <= 1) | beyond the window the network extrapolates in time and produces spurious dips |

## Results (`results/lispan/spandb/`, figures `report/spandb/figures/`)

- 47 cells -> 35 fitted, 12 skipped: 8 without two usable currents (Li 2023b: areal capacity; Park 2023: only a first
  cycle plus one other; Kakiage 2024: cell capacity), 4 with no pair inside 0.1-1 C (Wu 2023b 2-3 C, Shao 2024,
  Chen 2024 C4 at 0.01-0.05 C).
- **22 of 35 fitted cells within 25 mV** (median 13.9 mV), the level of the model on its own paper's cell
  (Simanjuntak 19.9 mV here, 17 mV in the tool validation).
- **Network vs FV at the fitted parameters** (`--fv-check`): median 1.9 mV, max 4.9 mV over those 22 cells.  Larger
  values (6-28 mV) only for cells the model does not describe (beyond the time window or at box edges).  The misfit
  is the model's, as in the six-dataset validation.
- By electrolyte family (`sdb_misfit.png`):

| family | fitted | <= 25 mV | cells above 25 mV |
|---|---|---|---|
| carbonate | 12 | 7 | Shi 2024 C1/C2 (34, 39), Wang 2024 C1 (36), Ma 2026 C1/C2 (26, 47) |
| dilute ether | 6 | 2 (Chen 2019 C1 DOL/DME 15, Qin 2024 C1 DEE 11) | Wang 2023 (DOL/DME + LiNO3, 82), Jia 2024 C1/C2 (DOL/DME, 48, 38), Wu 2024 C3 (DME, 52) |
| LHCE | 5 | 5 | - |
| HCE | 2 | 1 (Chen 2024 C2, 2,5-DMTHF, 10) | Chen 2024 C3 (THF, 60) |
| fluorinated (commercial) | 3 | 2 | Zuo 2024 C4 (64) |
| other liquid | 1 | 1 (Li 2023, DMMS silane, 11) | - |
| polymer / solid | 6 | 4 (gel, poly-DOL x2, PISE) | Shi 2023b (LLZO, 72), Jin 2024 (hydride, 57) |

  Dilute solvating ethers mostly fail, weakly solvating DEE and the LHCEs fit: consistent with polysulfide
  dissolution, which the model does not contain.  The two solid inorganic electrolytes need polarizations far above
  the model's series-resistance box.

- **Blind predictions** (`sdb_predictions.png`): for the 22 described cells, currents between the two calibration
  currents are predicted at 10-25 mV (0.8-2.2x the fit misfit, 8 predictions); extrapolated currents at 16-55 mV
  (1.3-4.5x, 7 predictions).
- **Same electrode, different electrolyte** (`sdb_controlled.png`; sd = sd_total):
  - Chen 2024: Z = 95 +- 5 Ohm cm2 for the HCE cell vs 0 +- 7 for the LHCE cell.
  - Qin 2024: DEE, DEE/ETFE (LHCE) and LHCE + 10 % Py13TFSI share dU0_2 = 35-36 +- 6 mV; Z = 17, 38, 7 Ohm cm2
    (+- 6-7); w_S 0.68-0.71.
  - Chen 2019 (Se0.06SPAN): d = +8 +- 7 mV (ether) vs -31 +- 6 mV (carbonate), a shift of -39 +- 9 mV.
  - Wu 2024: DBE/TTE vs DME/TTE not interpreted (k0_1 of the DME/TTE cell at the box edge, wide sd).
- w_S > 1 on an S basis (Hu 2023, Huang 2023, You 2024, Simanjuntak with its current converted from the electrode
  basis: 1.25-1.49): up to w_S 1.34 (1675 mAh/g, the theoretical capacity of S) the cell simply delivers more than the
  model's chain allows (1254 mAh/g S); values of 1.4-1.5 exceed S itself and point to a basis or conversion issue (see
  "w_S and the sulfur content"; corrected 2026-11-03: not a geometry effect).  Parameters are
  effective; comparisons within a paper are more reliable than absolute values across papers.

## w_S and the sulfur content

The tool does not measure the S content; w_S is the capacity (and current) scale between the data basis and the model's
sulfur.  Check on the described cells (misfit <= 25 mV):
- capacity per g SPAN (8 cells with a reported S content 37.8-47.6 wt%): w_S follows the S content (r = 0.89) with
  w_S / S fraction = 1.02-1.48 (median ~1.35);
- capacity per g S (9 cells): w_S = 1.14-1.43 in eight, the same factor (Shi 2023a C3: 0.96, at the 25 mV limit with box-edge
  parameters).
So real coin cells deliver ~1.2-1.4x the model cell's capacity per g S.  First read as a geometry/transport factor;
the geometry test (docs/GEOMETRY.md, 2026-11-03) rules that out: coin-cell geometries change the fitted w_S by < 1 %.
The model's chain (PAN-S4-PAN, 6 e- per 4 S) caps the capacity at 1254 mAh/g S, while S itself allows 1675: w_S
1.2-1.34 means the SPAN delivers 1.6-1.8 e- per S instead of the model's 1.5, a stoichiometry limit of the model.  w_S / S fraction is a relative utilization,
meaningful within a paper (Qin 2024: 1.42/1.44/1.48; Chen 2024 LHCE 1.27 vs HCE 1.02); as an S-content estimator it
would be good to ~+-15 % only.  The S content must come from elemental analysis; a blind test of w_S against it needs
geometry inputs in the network.

## Network v3 (0.08-3 C)

Run started 2026-10-30 into `results/lispan/spandb_v3s1/` (same rules, ~3-4 min per cell).  Interrupted twice by
container restarts; superseded by v4 (below) before it completed, so it is kept as a partial run and not summarized.

## Network v4 (0.08-3 C), 2026-11-02

Same rules and SPAN-DB snapshot, network `chem_v4_warm_salt_s0` (docs/PHASE3B_CHEM_PINN.md, "v4 results"; floor in
`NETWORK_SD`).  45 min on 2 workers (2-3.5 min per cell; v2 46 min, v3 3-4 min per cell).

    python scripts/lispan_spandb_fit.py --spandb <span_db> --network results/lispan_chem_runs/chem_v4_warm_salt_s0/final.pt \
        --out results/lispan/spandb_v4ws --workers 2 --fv-check
    python report/spandb/compare_networks.py            # v2 vs v4 -> report/spandb/figures/sdb_v2_v4.png, compare_v2_v4.json

With the wider range the pair rule picks the slowest and fastest currents inside 0.08-3 C, so 32 of the 35 cells
fitted by both networks are calibrated on a wider pair (only Shi 2023a C3, Shi 2023b C4 and Wang 2023 keep theirs).

| | v2 (0.1-1 C) | v4 (0.08-3 C) |
|---|---|---|
| fitted cells | 35 | 38 (+ Wu 2023b C1/C2 at 2 + 3 C, + Shao 2024 C2) |
| misfit <= 25 mV | 22 | 26 (+ Wu 2023b C1/C2 10.0/10.1, Chen 2024 C3 16.7, Shi 2024 C2 24.4; none lost) |
| median misfit, all fitted | 17.9 mV | 18.4 mV |
| network vs FV at the fitted parameters (cells <= 25 mV) | median 1.9, max 4.9 mV | median 0.74, max 3.4 mV |
| blind predictions scored (cells <= 25 mV) | 15 | 51 |
| between the calibration currents | 8, median 13.9 mV, 8 within 25 | 39, median 19.3 mV, 30 within 25 |
| extrapolated (up to 2.5x) | 7, median 27.5 mV, 3 within 25 | 12, median 25.4 mV, 6 within 25 |

What changes with v4:
1. **More cells and the fast currents.**  Wu 2023b (2-3 C only) is now reachable; most cells are calibrated on their
   slowest and fastest currents (e.g. Chen 2019 0.4 + 2 A/g, Chen 2024 0.5 + 2-2.5 C, Wu 2024 0.25-0.5 + 2.5 A/g), as the
   Phase 2 protocol recommends, and the other currents become blind interpolation tests.
2. **The misfit is the model's, even more clearly.**  The network is 2.5x closer to FV than v2 at the fitted
   parameters.  Cells whose misfit grows with the wider pair (Li 2023 10.6 -> 16.0, Shi 2023a C2 11.7 -> 18.1, You
   2024 11.0 -> 16.3, Ma 2026 C1 25.6 -> 53.2, Jia 2024 C2 38 -> 59 mV) are cells whose rate dependence the model does
   not follow over the wider span (the Phase 2 finding: real cells lose capacity with rate faster than the model).
3. **A low misfit needs a blind prediction to back it.**  Six of the 26 cells within 25 mV miss an in-between current
   by more than 25 mV: Chen 2024 C3 (THF HCE; the 1.5 C curve covers only 32 % of the window, the 1.0 C prediction misses
   by 99 mV), Shi 2024 C2 (42 and 74 mV; 102 mV extrapolated), Wu 2024 C2 (34-52), Hu 2023 (27-42), Wu 2023 C1 (34) and Simanjuntak (26.9,
   marginal).  Proposed reading rule: a cell is described when the misfit is <= 25 mV AND every in-between prediction is
   <= 25 mV: 20 cells (17 with at least one such prediction, 3 without one).
4. **Parameters depend on the rate span.**  For the 22 cells described by both networks (21 on a wider pair with v4),
   the v4 - v2 shift in units of the combined sd_total has a median of 0.4-1.5; within 2 sd: k0_1 88 %, dU0_2 82 %,
   dU0_3rel2 79 %, w_S 73 %, b_12 70 %, b_3 68 %, d 64 %, Z_CC 61 %.  With the network error small (item 2), these
   shifts are model-form error: d, Z_CC and the OCV slopes absorb the rate dependence the model lacks, so they are
   effective values for the rate span used.  Compare cells only on comparable pairs.
5. **The same-electrode comparisons hold** (v4 values, sd_total):
   - Chen 2019 (Se0.06SPAN): d = +24 +- 7 mV (ether) vs -18 +- 7 mV (carbonate), a shift of -42 +- 9 mV (v2: -39 +- 9).
   - Chen 2024: Z = 93 +- 3 Ohm cm2 for the HCE cell vs 27 +- 2 for the LHCE cell (v2: 95 +- 5 vs 0 +- 7): the
     difference holds, the LHCE value moves with the 2.5 C curve.
   - Qin 2024: dU0_2 = 34 / 37 / 35 +- 6-7 mV (v2 35-36); Z = 39 / 47 / 9 Ohm cm2 (+-3; v2 17 / 38 / 7): LHCE + IL
     lowest in both.
6. **Data issue:** Shao 2024 C2 (now inside the range) pairs a curve labelled "CIHP-SPAN" with a "2nd" cycle and
   fits at 227 mV (both curves beyond the window).  The two curves are probably not one cell's rate test; to check in
   SPAN-DB.

## All cells of the 2026-11-03 snapshot (95 papers), network v4

SPAN-DB after the extraction of 95 papers (542 PDFs triaged: A 100, B 167, C 31, D 244; 1017 cells, 4078 curves, 965
flagged).  Same rules plus the doped-SPAN basis below; 84 min on 2 workers.

    python scripts/lispan_spandb_fit.py --spandb <span_db> --network results/lispan_chem_runs/chem_v4_warm_salt_s0/final.pt \
        --out results/lispan/spandb_v4ws_1103 --workers 2 --fv-check
    python report/spandb/make_spandb_figures.py --spandb <span_db> --results spandb_v4ws_1103 --tag v4_1103 --range "0.08-3 C"
    #  -> report/spandb/figures/v4_1103/sdb_*.png, report/spandb/numbers_v4_1103.json

**Described cell** (make_spandb_figures.described): fit misfit <= 25 mV, every scored in-between blind prediction
<= 25 mV, network vs FV at the fitted parameters <= 5 mV, and w_S <= 1.6 (above it the capacity exceeds the model's
theoretical capacity on any basis: a basis error is more likely than a real cell).

| | cells |
|---|---|
| with discharge curves at >= 2 currents | 115 |
| fitted | 100 (14 without two usable currents: cycle-1-only, areal or cell capacity; 1 outside 0.08-3 C) |
| misfit <= 25 mV | 69 (median 15.2 mV) |
| described | 41 |

Network vs FV at the fitted parameters (misfit <= 25 mV): median 1.1 mV; above 5 mV only Chen 2020 C4 (13.6 mV, curves
end at 41 % of the window, w_S 2.39) and Wu 2023b C2 (5.6 mV).

By electrolyte family (fitted / misfit <= 25 mV / described): carbonate 37 / 31 / 16, dilute ether 23 / 14 / 9, LHCE
10 / 9 / 7, HCE 3 / 2 / 1, fluorinated 4 / 2 / 2, other liquid 9 / 5 / 2, polymer or solid 13 / 5 / 4, not reported
1 / 1 / 0.  With 23 dilute-ether cells, 9 are described: "dilute ethers fail" (2 of 6 in the 47-cell set) does not
hold as a rule.  The 20 DOL/DME cells (with or without LiNO3/FEC) split: 8 described, 5 with misfit <= 25 mV but a
missed check, 7 above 25 mV (Heo 2019, Huang 2019, Kong 2022, Wang 2023, Jia 2024 C1/C2, Shao 2024 = data issue); the
two pure-DME cells fail (Jiang 2020 C4, Wu 2024 C3); DEE (Qin 2024) is described.  The electrolyte family alone does not
decide whether the model applies.
All five LGPS all-solid-state cells fail (96-156 mV).

Blind predictions on the 69 cells with misfit <= 25 mV: 99 in-between currents, median 21.5 mV, 65 within 25 mV; 38
extrapolated (up to 2.5x), median 35.7 mV, 11 within 25 mV.  Calibrate on the slowest and the fastest current of
interest.

Within-paper sets with >= 2 described cells (comparisons on one electrode): Chen 2019, Chen 2020 (C1-C3), Wei 2021,
He 2022, Liu 2022, Shi 2023a, Chen 2024, Qin 2024, Wang 2024, Zuo 2024.  The four comparisons of the previous sections
keep their values with this run.

**Se/Te-doped SPAN** (new in lispan_spandb_fit.py): capacities per g (S + Se), per g (S + Te) or per g SeS2 are fitted on
that basis ('chalcogen_basis'; a current basis entered as "S" or not reported is taken as the same basis, because
these papers define 1 C on the S + Se/Te mass).  11 such cells fitted; 3 described (Li 2019 C1, Zhang 2020c C6,
2018 t1687pdf C1); w_S is then per g of chalcogen and not comparable with S-basis cells.

**Data issues to check in SPAN-DB** (read only here):
- Shao 2024 C2: a "CIHP-SPAN" curve paired with a "2nd" cycle (227 mV): not one cell's rate test.
- Warneke 2017 C1 (DME/DOL/DMTS, 1 + 4 C): w_S at its bound 3.0 and 317 mV: capacity or current basis.
- w_S > 1.6 (capacity above theoretical): Chen 2020 C4 (2.39, basis "S implied"), Lu 2020 C2 (2.47, basis unknown),
  Jerez 2021 C1 (1.86).
- Song 2021 C1/C2 (carbonate, 1-3 V): fit at 13 / 23 mV only with d at the -200 mV bound: check the digitized
  voltage axis.
- Doped-SPAN tests store c_rate_basis "S" while their definition is per (S + Se) or (S + Te).

## All cells of the 120-paper snapshot (2026-11-03), network v4 (superseded by the final database below)

SPAN-DB with 120 papers extracted (542 triaged: A 97, B 169, C 32, D 244; 1185 cells, 4513 curves, 1066 flagged).
Same rules as the 95-paper run.  The FV check now has a 180 s limit per solve (`two_curve.FV_TIMEOUT_S`): without it
two cells (2013 Wang C1, 2016 An C1) held their workers for more than 15 min in a stiff solve.

    python scripts/lispan_spandb_fit.py --spandb <span_db> --network results/lispan_chem_runs/chem_v4_warm_salt_s0/final.pt \
        --out results/lispan/spandb_v4ws_120 --workers 2 --fv-check
    python scripts/lispan_spandb_fit.py --spandb <span_db> --out results/lispan/spandb_v4ws_120 --summary-only
    python report/spandb/make_spandb_figures.py --spandb <span_db> --results spandb_v4ws_120 --tag v4_120 --range "0.08-3 C"

| | cells |
|---|---|
| with discharge curves at >= 2 currents | 131 (64 papers fitted) |
| fitted | 113 (17 without two usable currents, 1 outside 0.08-3 C) |
| misfit <= 25 mV | 75 (median 15.2 mV) |
| described | 44 (30 papers) |

- Network vs FV at the fitted parameters (misfit <= 25 mV): median 1.1 mV; above 5 mV only Chen 2020 C4 (13.6), Wu 2023b
  C2 (5.6), 2014 20140515 C1 (5.0).
- By family (fitted / <= 25 / described): carbonate 45 / 37 / 19, dilute ether 25 / 14 / 9, LHCE 10 / 9 / 7, HCE 3 / 2 / 1,
  fluorinated 5 / 2 / 2, other liquid 9 / 5 / 2, polymer or solid 15 / 5 / 4, not reported 1 / 1 / 0.  Dilute ethers:
  DOL/DME 22 cells (8 described, 5 misfit <= 25 but a check fails, 9 above 25 mV), DME 2 (both fail), DEE 1 (described).
  All five LGPS all-solid-state cells fail (96-156 mV).
- Blind predictions (cells with misfit <= 25 mV): 101 in-between, median 21.5 mV, 66 within 25 mV; 45 extrapolated,
  median 36.8 mV, 12 within 25 mV.
- The 25 papers added after the 95-paper run (mostly 2007-2017) contribute 13 fitted cells, 6 within 25 mV, 3 described:
  older papers fit worse (lower-quality figures, older electrolytes).
- Within-paper sets with >= 2 described cells: 11 papers (Li 2017, Chen 2019, Chen 2020, Wei 2021, He 2022, Liu 2022,
  Shi 2023a, Chen 2024, Qin 2024, Wang 2024, Zuo 2024).  The Chen 2019, Chen 2024 and Qin 2024 comparisons are unchanged.
- Real-cell resistance (two_curve.z_cell, docs/GEOMETRY.md) for 34 described cells with a reported loading:
  numbers_v4_120.json, "z_cell_described".
- New data issues: 2014 20140515 C1/C2 (w_S 2.5-2.9: basis), Li 2017 C3 (d at -200 mV with an 11 mV fit: voltage axis);
  the issues of the 95-paper run remain.

## Final database (2026-11-14), network v4 - the reference set

SPAN-DB complete: 542 PDFs triaged (A 106, B 175, C 17, D 244), 297 articles extracted (every A, B and C paper with
data), 2933 cells, 8001 curves (5732 ok, 2269 flagged).  Snapshot staged from the owner's folder
(`_claude_transfer/spandb_final_db_20261114.tgz`, md5 c537103b..., and `spandb_final_curves_20261114.tgz`, md5
7d6e9956...).  Same rules and network (chem_v4_warm_salt_s0) as the 120-paper run.  The 131 cells of that run were
checked to be unchanged (every curve row, points file, test, cell, electrode and material row hashed in both snapshots:
identical), and a refit of two of them reproduced the old JSONs bit for bit, so their results were reused; only the 40
new cells with two or more currents were fitted (34 min):

    python scripts/lispan_spandb_fit.py --spandb <span_db> --network results/lispan_chem_runs/chem_v4_warm_salt_s0/final.pt \
        --out results/lispan/spandb_v4ws_final --workers 2 --fv-check --cells <the 40 new cells>
    python scripts/lispan_spandb_fit.py --spandb <span_db> --out results/lispan/spandb_v4ws_final --summary-only
    python report/spandb/make_spandb_figures.py --spandb <span_db> --results spandb_v4ws_final --tag v4_final --range "0.08-3 C"
    python report/spandb/analyze_spandb.py --spandb <span_db> --results spandb_v4ws_final --tag v4_final --earlier spandb_v4ws_120

**Funnel:** 171 cells with >= 2 currents -> 141 fitted (76 papers; 25 without two usable currents, 5 outside 0.08-3 C)
-> 92 within 25 mV (median 15.2 mV) -> **55 described (38 papers)**.  Network vs FV at the fitted parameters: median
1.06 mV; above 5 mV only Chen 2020 C4 (13.6), Wu 2023b C2 (5.6), 2014 20140515 C1 (5.0).

**By electrolyte class** (fitted / <= 25 mV / described; Wilson 95 % interval of the described share):

| class | fitted (papers) | <= 25 mV | described | described share |
|---|---|---|---|---|
| carbonate | 62 (40) | 50 | 28 | 45 % (33-57) |
| dilute ether | 31 (23) | 15 | 10 | 32 % (19-50) |
| LHCE | 10 (6) | 9 | 7 | 70 % (40-89) |
| HCE | 4 (3) | 2 | 1 | 25 % (5-70) |
| fluorinated | 5 (3) | 2 | 2 | 40 % (12-77) |
| other liquid | 10 (7) | 6 | 3 | 30 % (11-60) |
| polymer / solid | 16 (11) | 5 | 4 | 25 % (10-49) |

Dilute ethers: DOL/DME 23 (13 within 25 mV, 8 described), DME 4 (all fail), DEE 1 (described), other 3 (1).  LGPS
all-solid cells: 5, all fail (96-156 mV).  Logistic GEE (cells clustered by paper, carbonate = reference): LHCE odds
ratio 2.8 (0.8-9.7, p = 0.10), every other class compatible with carbonate; sulfur loading: odds ratio 0.51 per e-fold
(0.22-1.19, p = 0.12, 105 cells), i.e. denser / heavier electrodes tend to be described less often (consistent with the
geometry test, not significant).

**Blind predictions:** 172 in-between currents, median 25.8 mV, 82 within 25 mV (48 %); 60 extrapolated, median
36.8 mV, 16 within 25 mV.  The in-between share dropped from 65 % (120-paper run) because the new cells carry many
predictions (e.g. Huang 2018 C3: 4).

**Out-of-sample check of the rules** (written on the first 47 cells): the 28 new fitted cells (12 papers) give 61 %
within 25 mV and 11 described (39 %), against 66 % and 39 % for the 113 cells of the 120-paper run; the rules hold.

**Parameters of the 55 described cells** (`report/spandb/analysis_v4_final.json`, figure `sdb_params_family.png`;
linear mixed model value ~ class + (1 | paper)): absolute step potentials U0_1 / U0_2 / U0_3 (offsets + d) for carbonate
2169 / 1979 / 1635 mV.  Class effects are within error except the polymer / solid cells' step 1 (+77 mV, 7-147,
p = 0.03; 4 cells) and dilute ethers' step 1 (+38 mV, -5 to +82, p = 0.09).  Spread: U0_1 sd between papers 41 mV,
within a paper 46 mV; U0_2 14 / 68 mV; U0_3 5 / 119 mV; real-cell resistance 72 / 41 Ohm cm2; utilization w_S per S
0.21 / 0.13; ln k0_1 0.79 / 1.32.  Reading: the step potentials vary MORE between cells of one paper (different
electrolytes, additives, electrodes) than between paper averages, while the resistance and the utilization vary mostly
between papers (laboratory, loading, cell build).  Median real-cell resistance 37 Ohm cm2 over 40 described cells with
a loading (9 at the lower bound 0).

**Trends with the material** (mixed models, described liquid cells): no effect of the synthesis temperature on U0_1,
U0_2 or U0_3 (47 cells / 32 papers, 155-500 C; slopes -0.04, -0.16, +0.02 mV/K, all p > 0.3) - hypothesis H3 not
supported at this resolution; utilization independent of loading (-0.04 per e-fold, p = 0.71) and of S content (p =
0.39) - H4 not supported; U0_2 rises with loading (+39 mV per e-fold, CI 0.1-78, p = 0.049, 39 cells / 27 papers):
borderline, and of the size of the geometry bias (step 0/1), so not interpreted as chemistry until network v5.
Se / Te doping (H5): medians U0_1 +22 mV, U0_2 +44 mV (Se, 7 cells) vs undoped, too few for a test; chalcogen-basis
cells 11 fitted, 3 described.

**Within-paper contrasts** (`sdb_contrasts.png`): 14 papers with >= 2 described cells, 20 pairs (electrolyte 5, additive
5, electrolyte + additive 6, material 2, electrode 1, anode 1).  Examples (difference / combined sd_total):
Chen 2024 HCE vs LHCE: Z +66 Ohm cm2 (z 20), d -50 mV; Chen 2018 LiPF6/EMC:FEC -> LiFSI/EMC: d -81 mV, Z +85;
Qin 2024 DEE -> DEE/ETFE: d -22 mV, ionic-liquid additive Z -38; Guo 2023 dual additive: Z -79; Dai 2018 CTAC volume:
Z +65; He 2022 TMS-N3 additive: U0_2 +118 mV, U0_3 +247 mV; Chen 2020 BEAQ redox mediator: U0_2 -56 mV, Z +93;
Wang 2024 material C4 -> C7: U0_2 -208 mV, d -71 mV; Zuo 2024 C5 -> C6: no difference.  19 of 20 pairs differ by more
than 2 combined sd in at least one parameter: sd_total (statistical + network floor) is the right yardstick for
differences inside one cell build, but does not include model-form error, so a "significant" difference is an
effective-parameter difference, not yet a mechanism.  Li 2017 C3 -> C4 (d at the -200 mV box edge) is not interpreted.

**Data issues for SPAN-DB** (unchanged rules, new cells added): w_S > 1.6 (basis or mass): 2014 20140515 C1/C2, Warneke
2017 C1, Chen 2018 C1, Chen 2020 C4, Lu 2020 C2, Jerez 2021 C1; d at the -200 mV box edge: Frey 2017 C1, Li 2017 C3,
Song 2021 C1/C2, Jia 2024 C1/C2 (and the LGPS cells): check the voltage axis or the reference electrode of those panels.

## Final database refitted with network v5 (geometry), 2026-11-19/20

**Setup.** `scripts/lispan_spandb_fit.py --network results/lispan_geo_runs/geo_v5_warm_s0/best.pt --fv-check` on the
2026-11-14 snapshot (171 cells with >= 2 currents; same curve and pair rules).  Each cell is fitted in a model cell with
its own geometry (docstring of the script, docs/GEOMETRY.md): model-S loading m_eq = w_S x loading in the data basis (the
model cell carries the real current density; one correction iteration on w_S), thickness when reported (17 cells), else
f = 3 with refits at f = 2 and 4 (99 cells), loading prior 1.22 x 0.95 mg/cm2 when no loading is reported (25 cells,
refits at x0.5 / x2); 23 geometries clipped to the box (f 1-5, L 20-200 um); the refit spread is added in quadrature to
sd_total (`sd_total_geo`).  Z is per real electrode area (Z_cell = Z for cells with a reported loading).  22 fits carry
the `transport_load` flag (Theta > 0.006 A/m), 1 `outside_domain` (Shi 2023 C2, 5.2 mg S/cm2).

**Fit-tool changes made during the refit** (src/dfn_pinn/lispan/two_curve.py; docs/TWO_CURVE_TOOL.md):
- data-informed start (w_S from the slowest curve) added to the multi-start;
- Z upper bound 2000 Ohm cm2 per real area for v5 (`Z_MAX_GEO`; 500 Ohm cm2 cut 4 light, resistive cells: an HCE cell at
  0.29 mg S/cm2 needed ~740, a solid-electrolyte cell ~1040);
- **window penalty**: one residual per curve, 10 V x (T_end - 1) when the data run past the network window.  Without it
  48 of 141 v4 fits and 49 of 141 v5 fits ended with data beyond the window (T up to 1.8; 43 v5 fits above 1.02), where
  the network extrapolates in time; some of these were alias minima (e.g. Qin 2024 C3: w_S 0.49 and step 3 pushed to
  the top of the box at 12.6 mV vs w_S 0.71 and a normal step 3 at 12.8 mV; Guo 2023 C4 the same) that produced false
  within-paper shifts of U0_2 (+80 mV).  With the penalty: 13 v5 fits above T 1.02 (cells the model cannot fit inside
  the window), and the alias cases return to the v4 solutions.  The 49 v5 cells and the 48 v4 cells were refitted with
  the penalty; v4 with the same rules is kept as `results/lispan/spandb_v4ws_final_pen` (the original v4 reference set
  `spandb_v4ws_final` is unchanged: penalty + data start lose 3 described cells there, 55 -> 52; the parameters of the
  other described cells are identical, 19 non-described fits get worse by > 2 mV).

**v4 vs v5 with the same fitting rules** (`report/spandb/compare_v4_v5.py --v4 spandb_v4ws_final_pen`,
`compare_v4pen_v5.json`, figure `figures/sdb_v4pen_v5.png`; misfits are rms in mV):

| | v4 (fixed test cell) | v5 (cell geometry) |
|---|---|---|
| fitted | 141 | 141 |
| misfit <= 25 mV | 89 | 97 |
| median misfit, all fitted / within 25 mV | 20.1 / 15.1 | 17.3 / 14.5 |
| well described (cells / papers) | 52 / 36 | 56 / 37 |
| blind, between calibration currents (172): median, <= 25 mV | 25.9, 80 | 27.0, 78 |
| blind, outside (60-62): median, <= 25 mV | 38.8, 16 | 42.3, 17 |
| network vs FV at the answer, cells <= 25 mV: median / max | 1.0 / 13.6 | 1.5 / 27.4 |

Described by both 46, by v4 only 6 (An 2016 C1 and Chen 2020 C3 fail the network-vs-FV check narrowly at 5.0 / 5.1 mV,
Huang 2023 C1 and Zhang 2020 C6 at 9.5 / 11.2 mV (transport load up to 0.0045 / 0.013 A/m), Dai 2018 C3 and He 2022 C2
because one in-between prediction is 25.9 / 26.1 mV), by v5 only
10 (5 dilute-ether cells, among them Li 2017 C1/C2 and Liu 2024 C2 whose v4 misfits were 29-58 mV).  The 35 v4 cells
with Z at 0 (the thin-cell signature of the known-truth test): median misfit 23.2 -> 16.4 mV, described 13 -> 16.
Per class (described / fitted, v4 -> v5): carbonate 27 -> 27 / 62, dilute ether 10 -> 14 / 31, LHCE 7 -> 6 / 10, HCE 1 / 4,
fluorinated 2 / 5, other liquid 3 / 10, polymer / solid 2 -> 3 / 16.

Parameters of the 46 cells described by both (v5 - v4, median and IQR): U0_1 +5.5 mV (0.2 to 11.9), U0_2 +10.3 mV
(0.1 to 14.6), U0_3 -0.6 mV (-34 to 14), ln k0_1 +0.16, b_12 +0.05, utilization per S +0.003, Z_cell +14 Ohm cm2 (11 to
20).  This is the size and sign the known-truth test predicted for coin-cell geometries (v4: dU0_2 -8 to -15 mV, Z_cell
-10 to -3, w_S < 1 %; v5's high-load offset adds ~+2-3 Ohm cm2 to Z).

**Chemistry with v5** (`report/spandb/analyze_spandb.py --results spandb_v5_final --tag v5_final` ->
`analysis_v5_final.json/.csv`, figures `figures/v5_final/`; numbers vs v4 with the same rules `analysis_v4_pen`):
1. LHCE: 6/10 described; GEE odds vs carbonate 1.9 (0.7-5.7, p 0.23) (v4 rules-matched 3.0, 0.9-10.4, p 0.08): the LHCE
   advantage is weaker with v5 (still the highest share, interval wide).  Dilute ether 14/31, odds 1.07 (v4 0.62).
2. Pure DME and LGPS still never described; polymer / solid 3/16 (odds 0.30, p 0.08).
3. Loading and description: odds of being described 0.30 per e-fold of loading (0.15-0.61, p 0.001) with v5 and with v4
   under the same rules (0.32, p 0.001; the original v4 run: 0.51, p 0.12) -> new, robust: high-loading cells are
   described less often by the model.  To be understood (transport beyond the 1-D model, window, or data).
4. U0_2 vs loading: +18 mV per e-fold (p 0.40) with v5, +33 (p 0.09) with v4 under the same rules, +39 (p 0.049) in the
   original v4 run -> the loading trend of U0_2 was mostly the v4 geometry bias, as suspected.
5. Mixed models (56 described cells, 37 papers), sd between papers / within a paper: U0_1 0 / 66 mV, U0_2 25 / 67, U0_3
   93 / 94, Z_cell 160 / 44 Ohm cm2, utilization 0.25 / 0.10 (v4: U0_2 14 / 68, U0_3 5 / 119, Z_cell 72 / 41): the step
   potentials of steps 1-2 still vary mainly within papers and the resistance between labs; U0_3 is no longer mainly
   within-paper.  Class effects: dilute ether U0_1 +52 mV (5-99, p 0.03; v4 +38, p 0.09), polymer / solid U0_1 +91 mV
   (12-171, p 0.02; v4 +77) and Z_cell +382 Ohm cm2 (180-585, p < 0.001; v4 +33, p 0.59: the v4 model cell could not
   express the resistance of solid cells).
6. Utilization: median 1.27 per S over 45 described S-basis cells (v4 1.22 over 41); no trend with loading or S content.
7. Synthesis temperature: U0_2 -0.25 mV per degC (-0.48 to -0.02, p 0.03; 50 cells) with v5 (v4: -0.16, p 0.31): the
   same direction as the within-lab SPAN300 -> SPAN500 series (-68 mV over 200 degC, -0.34 mV/degC); a signal to
   confirm (several trends were tested).
8. Within-paper contrasts (24 pairs in 15 papers; sd without the geometry prior, which is common to both cells; Z in
   real-cell Ohm cm2 for v5, model-cell for v4): electrolyte / additive changes still move Z clearly - Chen 2024 LHCE ->
   HCE +114 +- 6, Chen 2018 LiPF6 -> LiFSI +50 +- 4 (U0_2 +41 +- 20), Guo 2023 dual additive -44 +- 4, Qin 2024 +IL -22 +- 4,
   Chen 2020 + BEAQ -33 +- 9 (v4 +93: sign differs; both fits have k0_1 at the box edge and are non-unique, so this pair is
   not interpretable); material: Wang 2024 Se -> Te U0_2 -195 +- 24 mV with Z -8 +- 4.  He 2022 (TMS-N3) is no longer a
   described pair (C2 lost).
9. Out of sample: the 28 cells added last 18 within 25 mV (64 %), 12 described (43 %); the 113 earlier cells 79 (70 %)
   and 44 (39 %).

**Status.** `results/lispan/spandb_v5_final` (fit JSONs with `geo`, `geometry`, `sd_total_geo`) is the proposed new
reference set; `spandb_v5_final_nopen` is the run before the window penalty (kept), `spandb_v4ws_final_pen` v4 with
the same rules.  Logs: `results/lispan/spandb_v5_final.log` (+ `_run1.log`, `_zmax_rerun.log`, `_penalty_rerun.log`),
`spandb_v4ws_final_pen_rerun.log`.  Figures `report/spandb/figures/v5_final/`, `v4_pen/`; numbers
`report/spandb/numbers_v5_final.json`.

## Room-temperature rule and anode reference (2026-11-27)

The continuum model and the network are for room temperature, but the choice of the rate test did not look at the
temperature of the test. The fit also takes every voltage as measured against lithium, but five fitted cells have a
lithium-indium alloy anode (`docs/SPANDB_EXPLORATION.md` 3.13).

**Rule.** `test_temperature(db, test_id)` reads the temperature from the notes of the test (a number followed by
degC, between -60 and 120), else from the temperature field of the cell when it is a single number. Room temperature
= 15 to 35 degC, or not stated. `choose_rate_curves` now ranks the candidate tests with the room-temperature tests
first and then by the number of currents (default; `--no-prefer-room-temperature` gives the earlier choice).
The fit JSON (`info`) and `summary.csv` carry `test_temperature_C` and `room_temperature`.

    python scripts/lispan_spandb_fit.py --spandb <span_db> --network results/lispan_geo_runs/geo_v5_warm_s0/best.pt \
        --update-from results/lispan/spandb_v5_final --out results/lispan/spandb_v5_rt --workers 2
    python report/spandb/make_spandb_figures.py --spandb <span_db> --results spandb_v5_rt --tag v5_rt --range "0.08-3 C"
    python report/spandb/analyze_spandb.py --spandb <span_db> --results spandb_v5_rt --tag v5_rt --earlier spandb_v4ws_120

`--update-from` copies every cell whose chosen curves are the same as in the earlier folder (168 of 171) and fits
the others: He 2022 C1-C3, now with their 22 degC test.

| He 2022 | -10 degC test (before) | 22 degC test (now) |
|---|---|---|
| C1 (LHCE): Z, misfit, largest blind error | 276 +- 5 Ohm cm2, 10.9 mV, 15 mV | 333 +- 5.5 Ohm cm2, 14.0 mV, 20 mV: described |
| C3 (carbonate) | 327 +- 6 Ohm cm2, 17.3 mV, 23 mV | 399 +- 12 Ohm cm2, 22.8 mV, 38 mV: not described |
| C2 (LHCE) | 312 Ohm cm2, 18.0 mV, 26 mV | 398 Ohm cm2, 22.5 mV, 38 mV: not described |
| LHCE minus carbonate | Z -51 +- 8, U0_2 +53 mV | Z -66 +- 14, U0_2 -48 mV |
| Common shift d | -145 / -165 mV | +26 / +27 mV |

**Cells without a room-temperature rate test** (8; kept in the folder with `room_temperature = False`, never
"described", left out of the statistics unless `analyze_spandb.py --all-temperatures`): Weret 2012 C1-C2 (60 degC),
Liu 2019 C5 (60), Jiang 2020 C4-C6 (-20), Zhang 2021 C1 (70), Shi 2023 C4 (60).

**Cells with a Li-In alloy anode** (5 fitted; `anode_reference(anode)` returns "Li-In"; left out of the statistics
unless `analyze_spandb.py --all-anodes`): Zhang 2018 C1-C2 and Zhang 2020 C1-C3, all with the solid electrolyte
LGPS. A Li-In alloy sits about 0.6 V above lithium, so the curves are about 0.6 V lower than against lithium. The
common shift of the fit is limited to +-200 mV, and all five fits end at that edge with a misfit of 99 to 172 mV.
These are the "LGPS cells never described" of the sections above: the cause is the voltage scale, not the
electrolyte. They are not refitted with a shifted voltage, because the liquid-electrolyte model does not represent
a solid-electrolyte cell.

**Statistics with the two rules** (`report/spandb/analysis_v5_rt.json/.csv`, figures
`report/spandb/figures/v5_rt/`, `numbers_v5_rt.json`): 128 fitted cells, **54 described** in 36 papers.

| | v5_final (every cell) | v5_rt (room temperature, lithium reference) |
|---|---|---|
| Described / fitted: carbonate | 27 / 62 | 26 / 62 |
| dilute ether | 14 / 31 | 14 / 30 |
| LHCE | 6 / 10 | 6 / 9 |
| HCE | 1 / 4 | 1 / 3 |
| fluorinated; other liquid | 2 / 5; 3 / 10 | 2 / 5; 3 / 10 |
| polymer / solid | 3 / 16 | 2 / 6 |
| LHCE odds of "described" vs carbonate | 1.9 (0.7-5.7, p 0.23) | 2.8 (1.0-7.9, p 0.057) |
| Odds of "described" per e-fold of loading | 0.30 (0.15-0.61, p 0.001) | 0.34 (0.17-0.69, p 0.003; 93 cells) |
| Polymer / solid odds of "described" vs carbonate | 0.30 (p 0.08) | 0.69 (0.16-3.1, p 0.63) |
| Dilute ether, U0_1 vs carbonate | +52 mV (5-99, p 0.03) | +47 mV (14-80, p 0.005) |
| LHCE, Z_cell vs carbonate | -9 Ohm cm2 (p 0.85) | +67 Ohm cm2 (-6 to 140, p 0.07) |
| Dilute ether, Z_cell vs carbonate | +13 Ohm cm2 (p 0.76) | +46 Ohm cm2 (-15 to 108, p 0.14) |
| Polymer / solid, U0_1 and Z_cell | +91 mV (p 0.02), +382 Ohm cm2 (p < 0.001) | not estimable (2 described cells) |
| U0_2 vs synthesis temperature | -0.25 mV per degC (p 0.03; 50 cells) | -0.19 mV per degC (-0.42 to 0.04, p 0.10; 49 cells, 31 papers) |
| U0_2 vs loading | +18 mV per e-fold (p 0.40) | +5 mV per e-fold (p 0.80) |
| sd between papers / within a paper: U0_1, U0_2, U0_3 (mV) | 0 / 66, 25 / 67, 93 / 94 | 1 / 61, 16 / 67, 97 / 90 |
| sd between / within: Z_cell (Ohm cm2), utilization | 160 / 44, 0.25 / 0.10 | 64 / 44, 0.24 / 0.10 |
| Pairs of described cells in the same paper | 24 in 15 papers | 23 in 14 papers |
| Out of sample: newest cells, described | 12 of 28 | 12 of 27 |
| Out of sample: earlier cells, described | 44 of 113 | 42 of 101 |

Reading: the loading result and the ether shift of step 1 hold. The polymer / solid effects are withdrawn, and
polymer / solid cells are not described less often once the Li-In and the hot cells are left out. The
resistance spread between papers is smaller (64 instead of 160 Ohm cm2) because the hot and cold cells carried the
extreme values. The synthesis-temperature trend of U0_2 keeps its sign and loses significance; the model-free
version of that trend is in `docs/SPANDB_EXPLORATION.md` 3.6. The within-paper contrasts are the same except He
2022 (removed): Chen 2024 LHCE -> HCE +114 +- 6 Ohm cm2, Chen 2018 LiPF6 -> LiFSI +50 +- 4, Guo 2023 dual additive
-44 +- 4, Qin 2024 + IL -22 +- 4, Chen 2019 -32 +- 4, Wu 2023 additive -164 +- 10.

**Status.** `results/lispan/spandb_v5_rt` is the reference set from 2026-11-27. `spandb_v5_final` (every
temperature) is kept unchanged; `spandb_v5_roomT` holds the first refit of the three He 2022 cells (kept). Log:
`results/lispan/spandb_v5_rt.log`. Tests: `tests/test_lispan_spandb_fit.py` (temperature reading, the preference
for the room-temperature test, the anode reference).

## Files

- `scripts/lispan_spandb_fit.py` - the fits (rules above), `--summary-only` rebuilds the summary, `--update-from` refits only
  the cells whose chosen curves changed.
- `results/lispan/spandb_v5_rt/` - network v5 with the room-temperature rule (reference set from 2026-11-27).
- `results/lispan/spandb_v5_final/` - network v5, every temperature (reference set until 2026-11-27).
- `results/lispan/spandb/` - run 2 (this document): per-cell JSON, summary.csv/json, run.log.
- `results/lispan/spandb_run1/` - run 1 (before the rules above), kept for reference.
- `results/lispan/spandb_v3s1/` - network v3 (partial).
- `results/lispan/spandb_v4ws_120/` - network v4 on the 120-paper snapshot (the presentation set); figures `report/spandb/figures/v4_120/`.
- `results/lispan/spandb_v4ws_1103/` - network v4 on the 95-paper snapshot; figures `report/spandb/figures/v4_1103/`.
- `results/lispan/spandb_v4ws/` - network v4 (chem_v4_warm_salt_s0) on the 47-cell snapshot; `report/spandb/compare_networks.py` -> 
  `report/spandb/figures/sdb_v2_v4.png`, `report/spandb/compare_v2_v4.json`.
- `report/spandb/make_spandb_figures.py` -> `report/spandb/figures/sdb_{funnel,misfit,examples,predictions,controlled}.png`,
  `report/spandb/numbers.json`.
- `report/seminar/make_seminar_figures.py` -> `report/seminar/figures/` (network accuracy v2/v3, two-curve crops) for
  the group-seminar deck (Claude Slides artifact "PINN for Li-SPAN: group seminar").

## Per-cycle fits (2026-11-20)

The cycling series of the described cells are fitted cycle by cycle with the chemistry of these rate fits fixed
(active sulfur and polarization growth per cycle): docs/SPANDB_CYCLES.md.
