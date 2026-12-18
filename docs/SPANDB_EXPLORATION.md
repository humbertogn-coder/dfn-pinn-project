# SPAN-DB: exploration beyond the network fits (2026-11-27)

Purpose: look for information in SPAN-DB that the project had not used, and for conclusions that the earlier
analyses missed. The companion note `docs/SPANDB_ROBUSTNESS.md` reports the test of the carbonate result.

> **Correction, 2026-11-28 (label of the material, section 3.14).** The rule that labelled a SPAN as doped counted
> undoped control samples as doped and found Se / Te inside unrelated words. With the corrected rule the group is
> "SPAN with a dopant or additive" (74 series) against unmodified SPAN (189 series): 2.5 vs 7.9 % of the active
> material per 100 cycles (before: 2.7 vs 7.9 % with 82 vs 181 series). The result holds, but the group is broader
> than doping. Sections 3.6, 3.8 and 3.12 carry the corrected numbers.

Script: `report/explore/explore_spandb.py` (40 s). Numbers: `report/explore/explore_spandb.json`. Tables:
`report/explore/tables/`. Figures: `report/explore/figures/exp_*.png`.

## 1. What was not used before

| Information in SPAN-DB | Amount | Used before |
|---|---|---|
| **Temperature of each test** (test notes, cell field) | stated for 2651 of the 7317 curves; 548 curves are not at room temperature | never (see 3.13) |
| Digitized **charge** curves | 3474 of the 7317 curves with points | never (the model describes discharge only) |
| Cycling curves of cells **without a rate test** | 481 cycling series (444 at room temperature) | only the 86 series of the 77 cells with a rate fit |
| First cycle together with a later cycle | 319 cells, 153 papers | only as "activation" of the fitted series |
| Reported impedance values (scalars table) | 1019 values | never |
| Reported capacity retention (scalars table) | 188 values, 158 cells, 63 papers | never |

**Two rules for comparable data (2026-11-27; details in 3.13).**

- *Temperature.* Every number of this note uses the tests at room temperature only: stated test temperature between
  15 and 35 degC, or no stated temperature. 6769 of the 7317 curves with points remain.
- *Reference of the voltage.* Ten cells with curves have a lithium-indium alloy anode, which sits about 0.6 V above
  lithium. They are left out of every analysis of potentials (midpoint, branch voltages) and of the fitted cells;
  analyses of changes inside one cell (fade, gap, resistance slopes) keep them.
- *Label of the material (2026-11-28).* A SPAN is "unmodified" when its dopant entry starts with none / NR / NA and
  names no component that stays in the material. Se and Te are read as element symbols in the dopant entry. Every
  other entry is "other modifier" (catalysts, carbon fillers, other heteroatoms, coatings, co-monomers). Details in
  3.14.

The numbers with every temperature are in `explore_spandb.json` (`all_temperatures`) and in 3.13.

## 2. Methods (all model-free)

- **Registration** (`datasets.register`): a discharge curve is matched on a reference curve of the same cell and
  current with two numbers, `V(q) ~ V_ref(q / s) - delta`. `s` is the stretch of the capacity axis (active material
  left) and `delta` a uniform voltage loss. It is the model-free analogue of the per-cycle network fit. It agrees
  with the network on the same 116 cycles (r = 0.95 for the active material, 0.98 for the voltage loss) and recovers
  the truth in 54 simulated aged cells (`s` within 0.010; see `docs/SPANDB_ROBUSTNESS.md`, part C).
- **Capacity balance**: with the end voltage of the curve, the two numbers predict the end capacity,
  `q_rel = s * x_delta`. The capacity lost splits exactly into lost material `(1 - s)`, voltage loss
  `s (1 - x_delta)` and a remainder that measures what the two numbers do not explain.
- **Mean voltage at normalized capacity**: mean of V between 10 % and 80 % of the curve's own end capacity. It does
  not change when only material is lost.
- **Midpoint and gap**: for a cycle with both branches, midpoint = mean of the charge and discharge mean voltages
  (a proxy of the equilibrium potential); gap = their difference (hysteresis plus polarization).
- **Papers are the unit of inference**: mixed models with a random effect per paper, per-paper medians, or sign
  tests over papers. Screens with many tests report Benjamini-Hochberg q-values.
- Reference cycle for cycling: the first cycle >= 10 (see 3.2 for the reason).

## 3. Findings

Strength: **strong** = large sample, holds with papers as the unit and in the checks of section 5;
**moderate** = holds with papers as the unit but with a small sample, one confirmation, or a size that depends on
the model; **weak** = seen by rows only, or not surviving the correction for many tests.

### 3.1 Capacity fade is loss of active material (strong)

273 series, 253 cells, 128 papers, 575 later cycles; median registration misfit 7.2 mV.

- In the 125 series (74 papers) that lost at least 10 % of their capacity, the share of the loss that is lost active
  material is 0.97 (quartiles 0.85-1.04; 95 % interval of the median 0.93-0.99, papers resampled). The share from
  the voltage loss (the cut-off reached earlier) is 0.085 (0.04-0.14). 96 % of the series are mostly material.
- The share is the same in every electrolyte class (0.86-0.99; carbonate vs other p = 0.42 by paper).
- Typical rates per 100 cycles: active material 6.3 % (quartiles 0.7-17.0), extra voltage loss 43 mV (11-88).
  **The rate depends on the length of the test**: 8.8 % for tests of 20-60 cycles, 7.3 % (60-150), 4.7 %
  (150-400), 2.1 % (longer than 400). Rates per 100 cycles must be compared at similar lengths.

This confirms the earlier statement "lost capacity is mostly lost sulfur" on a sample six times larger and makes
it stronger. Figure `exp_fade.png` (left).

### 3.2 The first ~10 cycles are different: the whole voltage curve moves up (strong)

- Series referenced at cycle 2 or 3 (106 series, 64 papers): by cycles 4-15 the capacity has fallen to 0.96
  (0.93-0.98) while the registered curve is stretched (1.07) and 27 mV higher. The capacity balance does not close
  (remainder -0.10; it is 0.00 +- 0.014 when the reference is cycle 10 or later). The curve changes shape.
- With both branches (80 series, 48 papers): between cycle 2 and cycles 4-15 the discharge voltage rises by 78 mV
  (56-114) **and the charge voltage rises too**, by 54 mV (40-81). The midpoint rises by 68 mV (54-85).

So after the first discharge SPAN keeps changing for about ten cycles, and the change is a shift of the potential of
both branches, not a lower polarization. Consequences: (i) cycle 2 is not a good reference for a cycle analysis (the
network analysis already chose the first well-described cycle; the model-free one uses cycle >= 10); (ii) "some
carbonate cells gain voltage" in the earlier deck is this effect and is not specific to carbonate.

### 3.3 The extra voltage loss during cycling is a polarization (strong)

Charge and discharge curves of the same cycle: 1539 cycles, 545 cells, 216 papers. After cycle 10: 483 later
cycles, 228 series, 113 papers.

- When the discharge voltage changes by 20 mV or more (375 cycles), the charge voltage moves the opposite way in
  90 % of them (337), and in most cycles of 90 of 102 papers. Carbonate 94 %, dilute ether 77 %, polymer/solid 90 %.
- The charge voltage rises 1.2 mV per mV lost on discharge (quartiles 0.86-1.62).
- Median changes: discharge -44 mV, charge +64 mV; the gap grows by 104 mV, the midpoint moves by only +9 mV.

The extra voltage loss that the cycle analysis measures is therefore a growth of the polarization (resistance or
slower kinetics), not a fall of the equilibrium potential. This supports reading `dV` as resistance growth.
Figure `exp_charge_branch.png` (left).

### 3.4 SPAN has a voltage gap of about 0.3 V at zero current (strong)

Rate tests with both branches: 98 cells, 53 papers.

- Gap between charge and discharge at the slowest current: 0.36 V (quartiles 0.28-0.45).
- Extrapolated to zero current (58 cells with a loading): **0.32 V (0.28-0.38)**.
- No dependence on the sulfur content, the synthesis temperature or Se/Te doping, and none on the electrolyte
  class in these rate tests. In the cycling tests (cycles 5-50) dilute-ether cells do show a larger gap (0.47 vs
  0.38 V; p = 0.005 by paper; +0.12 V with the current as covariate, p = 0.014, 126 cells). The two samples disagree
  and the point is open.

Consequence for the model: the continuum model has no hysteresis. The discharge branch sits about 0.16 V below the
midpoint even at zero current, so the fitted "step potentials" describe the discharge branch and are not
equilibrium potentials (see 3.9).

### 3.5 The fitted resistance agrees with the charge curves, which the fits never saw (strong for described cells)

Resistance from the slope of the charge voltage against the current density, compared with the fitted `Z_cell` of
the network (discharge curves only):

| Cells | n (papers) | Rank correlation | Z_fit / R_charge (median) |
|---|---|---|---|
| all fitted | 56 (33) | 0.57 | 0.75 |
| fit within 25 mV | 46 (27) | 0.70 | 0.65 |
| **described** | 28 (19) | **0.79** | 0.59 |

This is an independent check of the fitted resistance with published data, and it shows that the "described" rule
selects the cells where the resistance can be trusted. The fitted value is lower than the charge-branch value
because part of the polarization goes to the kinetic parameter (see 3.9). Figure `exp_charge_branch.png` (middle).

Same electrode, two electrolytes (the 16 electrolyte or additive pairs of described cells of
`docs/SPANDB_FITS.md`): the difference of the fitted Z has the sign of the difference of the charge-branch
resistance in **9 of 10** testable pairs (rank correlation 0.70, p = 0.025) and of the model-free discharge slope
in 8 of 9 (0.82, p = 0.007). The exception is a pair whose fitted difference is not significant (Qin 2024 C1-C2,
4 Ohm cm2). Of the pairs shown in the decks, Chen 2024, Guo 2024, Chen 2019, Qin 2024 (additive) and Chen 2018
are confirmed in sign. Wu 2023 has only two currents and one partial curve, so no slope; at the common current of
2 C its gap between the branches is 0.32 V smaller with the additive, in line with the fit. He 2022 is no longer a
pair of described cells (3.13); its 22 degC fits and its 22 degC charge curves still agree in sign.

### 3.6 The potential of SPAN rises with its sulfur content (strong across papers, weak within papers)

Midpoint of the charge and discharge mean voltages, one row per cell (slowest current), every test with both
branches at a cycle between 5 and 50, lithium reference only: **302 cells, 140 papers**.

- **+3.9 mV per wt % of sulfur** (95 % interval 2.2 to 5.6; p < 0.001 with papers as random effect; 246 cells, 113
  papers; rank correlation +0.48). Medians: 1.955 V below 35 wt %, 2.015 V at 35-40, 2.038 V at 40-45, 2.057 V at
  45-50, 2.061 V above 50: about 100 mV over the range of published SPAN, most of it below 45 wt %.
- Both branches rise (charge +4.9 mV per wt %, p < 0.001; discharge +3.1, p = 0.029) and the gap does not change
  (p = 0.37): it is the potential, not the polarization.
- **Versions of the test** (`robustness_of_the_S_content_trend` in the JSON; all p < 0.001 unless stated):

| Version | Slope, mV per wt % | Sample |
|---|---|---|
| all cells | +3.9 (2.2 to 5.6) | 246 cells, 113 papers |
| unmodified SPAN only | +4.2 (2.4 to 6.0) | 194 cells, 92 papers |
| sulfur content between 35 and 55 wt % | +4.4 (2.3 to 6.5) | 222 cells, 105 papers |
| without 5 cells with a midpoint below 1.8 V | +3.8 (2.8 to 4.8) | 241 cells, 112 papers |
| midpoint between 1.9 and 2.2 V only | +2.5 (1.6 to 3.3) | 231 cells, 111 papers |
| medians per paper, robust line (Theil-Sen) | +3.7 (2.5 to 4.9); rank correlation +0.49 | 113 papers |
| medians per paper, unmodified SPAN | +4.2 (2.7 to 5.8); rank correlation +0.44 | 92 papers |
| **inside papers** with several sulfur contents | +3.0 +- 1.4 (p = 0.04); positive in 13 of 26 papers | 72 cells, 26 papers |

- **Synthesis temperature alone is not significant in this sample**: -0.14 mV per degC (p = 0.17; 254 cells, 120
  papers; rank correlation -0.17). In a joint model the sulfur content keeps its effect (+3.6 mV per wt %,
  p < 0.001) and the temperature has none (-0.07 mV per degC, p = 0.54). Temperature and sulfur content are linked
  (rank correlation -0.40).
- In the smaller sample of rate tests at the slowest current both trends are clear (temperature -0.50 mV per degC,
  p < 0.001, 82 cells, 47 papers; sulfur +6.4 mV per wt %, p < 0.001, 77 cells, 44 papers) and both stay in a joint
  model (-0.40 mV per degC, p = 0.007; +5.2 mV per wt %, p = 0.003; 72 cells).

Reading: across papers, SPAN with more sulfur has a higher potential, by 2.5 to 4.5 mV per wt % in every version of
the test. A higher synthesis temperature lowers the potential mainly because it lowers the sulfur content; whether
it has an effect of its own is open (none in the larger sample, some in the rate tests). **Inside papers the evidence
is weak**: the pooled slope has the same sign and size, but only half of the papers show it, because the sulfur
contents inside one paper differ little. This puts the earlier fit-based trend (U0_2 against synthesis temperature,
now -0.19 mV per degC, p = 0.10, 49 cells) and the group's Nature Materials series (-0.34 mV per degC) on a
model-free basis, and names the sulfur content as the variable that carries it. A synthesis series with measured
sulfur contents (same precursor, several temperatures) would settle the within-paper question.

History of this number: +3.7 (p < 0.001) with every temperature; +3.4 (p = 0.009; undoped p = 0.18) with the
temperature rule; +3.9 (p < 0.001; undoped p < 0.001) after the Li-In cells were removed. The nine Li-In cells have
midpoints of 1.27 to 1.47 V, and the linear model is sensitive to such points; the rank correlation of the per-paper
medians stayed significant throughout (0.35 to 0.49, p < 0.001). The label rule of 2026-11-28 (3.14) changed only
the two "unmodified" rows of the table (+4.3 and +4.5 before).
Figure `exp_midpoint.png`. Table `tables/midpoint_all_tests.csv`.

### 3.7 First cycle (strong)

319 cells, 153 papers with cycle 1 and a cycle between 2 and 5 of the same test.

- First discharge capacity / second: 1.32 (quartiles 1.24-1.47): **24 %** of the first discharge is not recovered.
  First-cycle charge / discharge capacity: 0.78.
- First discharge: 1818 mAh per g S (1664-2001); 73 % of the cells exceed the 1675 mAh per g of sulfur. Second
  discharge: 1402 mAh per g S.
- From cycle 1 to cycle 2 the **discharge** voltage rises by 269 mV (212-303) but the **charge** voltage by only
  33 mV (20-53) (121 cells with both). The first discharge follows a path that is not repeated.
- **LiNO3 explains the electrolyte difference.** In dilute ether with LiNO3 the ratio is 1.81 (38 cells, 18
  papers), without LiNO3 1.27 (15 cells, 10 papers); p < 0.001 by row and p = 0.001 by paper. Without LiNO3 there is
  no difference between carbonate and the other electrolytes (1.29 vs 1.31, p = 0.21 by paper). SPAN cells are
  discharged to 1.0 V, where LiNO3 is reduced; about 30 % of the first discharge of those cells is not SPAN.
- The ratio does not depend on the sulfur content (p = 0.75) or the synthesis temperature (p = 0.87).

Figure `exp_first_cycle.png`.

### 3.8 What goes with fast or slow fade (263 series, 124 papers; 48 tests)

| Factor | Active-material loss | Capacity loss | Voltage loss | Reading |
|---|---|---|---|---|
| **SPAN with a dopant or additive** (74 vs 189 series) | beta -0.47, p 0.0015, q 0.018 | p 0.004, q 0.035 | p 0.047, q 0.17 | **moderate-strong**: 2.5 vs 7.9 % per 100 cycles |
| Se or Te in the SPAN (37 series) against every other series | beta -0.43, p 0.037, q 0.16 | p 0.073, q 0.22 | p 0.051, q 0.17 | weak in the screen; see the groups below |
| Polymer / solid electrolyte | beta +0.45, p 0.11, q 0.28 | p 0.077, q 0.24 | p 0.70 | weak |
| Thicker lithium (89 series) | p 0.12 | beta -0.26, p 0.027, q 0.14 | beta -0.27, p 0.022, q 0.14 | weak |
| Higher sulfur content | beta +0.16, p 0.035, q 0.16 | p 0.054 | p 0.29 | weak |
| Higher synthesis temperature | p 0.052 | p 0.16 | beta -0.22, p 0.008, q 0.056 | weak |
| Carbonate; dilute ether | p 0.44; 0.60 | p 0.52; 0.58 | p 0.77; 0.76 | **no effect** |
| Loading, current, areal current, E/S, cell temperature | p >= 0.16 | p >= 0.29 | p >= 0.13 | no effect seen |

(beta: change in standard deviations of the normal score; q: Benjamini-Hochberg over the 48 tests. Longer tests give
lower rates, p < 0.001, as in 3.1.) The dopant-or-additive effect adjusted for the length of the test, the reference
cycle and polymer/solid: beta -0.46, p = 0.001.

**Groups of modifiers** (`fade_predictors.modifier_groups` in the JSON), each against the 189 unmodified series (97
papers, 7.9 % per 100 cycles, tests of 90 cycles in the median):

| Group | Series (papers) | Active material lost per 100 cycles | Mixed model | Adjusted | Per-paper medians |
|---|---|---|---|---|---|
| Se or Te in the SPAN | 37 (19) | 2.9 % (quartiles -2.0 to 10.6) | beta -0.48, p 0.019 | p 0.008 | p 0.035 |
| Other modifier | 37 (21) | 2.4 % (-0.1 to 8.6) | beta -0.46, p 0.016 | p 0.027 | p 0.032 |
| Any modifier | 74 (40) | 2.5 % | beta -0.47, p 0.0015 | p 0.0014 | p 0.0055 |

"Other modifier" = metal sulfide or oxide particles, CNT / graphene / rGO, carbon hosts, iodine, phosphorus, boric
acid, coatings, co-monomers and cross-linkers. The two groups do not differ from each other (joint model: -0.50 and
-0.46), so the data do not single out doping in the strict sense. The modified materials have longer tests (140-150
cycles in the median), which the adjusted model takes into account.

**Within papers** (64 pairs, 42 papers; same current and reference cycle, compared at the last common cycle):

| What differs | Pairs (papers) | Capacity gap | Share of the gap that is active material | Better cell also loses less voltage |
|---|---|---|---|---|
| electrolyte, same electrode | 24 (13) | 23 points | 0.99 | 11 of 11 papers |
| additive, same electrode | 10 (8) | 21 points | 1.05 | 5 of 8 |
| SPAN material, same electrolyte | 30 (21) | 7 points | 1.05 | 11 of 15 |

- Modified against unmodified SPAN in the same paper and electrolyte: the modified cell keeps more active material
  in 11 of 11 papers (14 pairs; median +7.6 points; sign test p = 0.001; 3 papers with Se or Te, 8 with another
  modifier: rGO, black phosphorus, TiO2, iodine, MoS2, a PDA coating, boric acid, FeS2). Its voltage loss is not
  consistently lower (p = 0.55).
- A third sample does not show the association: for the retention stated in the text of the papers (158 cells, 63
  papers; `docs/SPANDB_ROBUSTNESS.md`, part F) the mixed model with the length of the test gives p = 0.19.
- Within a paper the electrolyte changes the retention three times more than the material, and through the active
  material. Across papers no electrolyte class is better (table above and `docs/SPANDB_ROBUSTNESS.md`).

Caveat: pairs come from papers that set out to show an improvement, so the size of the gaps is biased upward. The
split of each gap into material and voltage is not affected in an obvious way. Figure `exp_fade.png` (right).

### 3.9 Caveats of the fitted parameters (strong, and important for the paper)

- **Z_CC and k0_1 share the polarization.** Over the 94 fits within 25 mV the two are correlated (rank correlation
  +0.58): cells with a fitted Z near zero have a low k0_1 instead. 21 % of all fits (13 % of the described ones)
  have Z below 1 Ohm cm2; in the five of them with charge curves the charge-branch resistance is 44 Ohm cm2. For
  those cells the split is arbitrary. A total polarization at a reference current would be a safer number than Z.
- **The fitted step potentials are not equilibrium potentials.** Over 76 fits within 25 mV, none of the three step
  potentials follows the model-free midpoint (rank correlation +0.13, +0.01 and +0.01; p = 0.26 to 0.95). They are
  discharge-branch shape parameters. Statements such as "the material sets the step potentials" should be tested
  with the midpoint (3.6), not with U0 alone.
- **Reported impedance does not validate or refute Z.** Only 16 fitted cells have an EIS value and an electrode
  area; rank correlation 0.26 (p = 0.33); six of them have a fitted Z below 1 Ohm cm2. EIS at open circuit measures
  a charge-transfer resistance that the model represents with k0, not Z.

### 3.10 Rate tests without a model (moderate)

115 cells, 62 papers, 464 curves registered on the slowest curve of the same test.

- At 5 times the slowest current the capacity is 0.86 of the slow one (quartiles 0.71-0.91); at 10 times, 0.76
  (0.58-0.87). The voltage loss is 109 mV and 179 mV.
- The curve is also compressed along the capacity axis: stretch 0.92 at 5 times (0.76-0.98) and 0.85 at 10 times.
  44 % of the cells are below 0.90 at 5 times, 29 % below 0.80. In the simulated model cells of the v5 design
  (32 cases, Z_CC = 0) the stretch at 5 times is 0.92-1.01. So roughly four in ten real cells lose accessible
  capacity with the current beyond what the model produces (an in-particle or pore transport limit).
- The network misfit grows with this loss (rank correlation -0.39 with the capacity at 5 times, p < 0.001, 94
  cells). The loading remains the best predictor of "described".

Figure `exp_rate.png`.

### 3.11 Reversible capacity and sulfur content (weak)

155 cells, 76 papers (slowest discharge at or below 400 mA per g S, cycles 2-20): 1375 mAh per g S (quartiles
1223-1545), 82 % of 1675, with no trend against the sulfur content (rank correlation -0.08). The sulfur contents
cluster at 41-47 wt %, so a capacity of the backbone cannot be resolved (line: 687 mAh per g S, interval 300-1074,
plus 293 mAh per g SPAN, interval 120-465).

### 3.12 Se/Te doping and the potential (not established)

Midpoint 30 mV lower than unmodified SPAN in the larger sample (2.017 vs 2.046 V; p = 0.007 by row, 0.10 by paper;
29 vs 238 cells, 17 vs 115 papers) and 25 mV lower in the rate tests (p = 0.04 by row, 0.12 by paper; 14 vs 67
cells). In a model with the sulfur content and the paper, Se/Te has no effect of its own (+22 mV, p = 0.33).
Resistance from the gap in rate tests: 35 vs 61 Ohm cm2 (p = 0.012 by row, 0.14 by paper; 7 vs 45 cells). Not
established. (Numbers with the label rule of 2026-11-28; before: 27 mV, p = 0.13 by paper.)

### 3.13 Two data-selection errors, found and corrected (strong)

**(a) Tests that are not at room temperature.** The model assumes room temperature, but the choice of the rate test
did not look at the temperature of the test.

- **11 of the 141 fitted cells** used a rate test at a stated temperature outside 15-35 degC: -20 degC (Jiang 2020
  C4-C6), -10 degC (He 2022 C1-C3), 60 degC (Weret 2012 C1-C2, Liu 2019 C5, Shi 2023 C4), 70 degC (Zhang 2021 C1).
  Three of them were "described" (He 2022 C1 and C3, Shi 2023 C4). Five are polymer/solid cells.
- **He 2022** has a rate test at -10 degC and one at 22 degC; the rule (most currents, then the first) took the
  cold one. Refitted with the 22 degC test: LHCE minus carbonate Z = -66 +- 14 Ohm cm2 (-51 +- 8 at -10 degC), so
  the resistance result keeps its sign. The step-2 difference changes sign (+53 mV at -10 degC, -48 mV at 22 degC)
  and the carbonate cell is no longer "described" at 22 degC (blind prediction 38 mV). The cold fits put the
  low-temperature polarization into the common shift (d = -145 and -165 mV), another sign that the fitted
  potentials absorb kinetics (3.9).

**(b) Cells with a lithium-indium alloy anode.** In 20 cells of SPAN-DB the anode is a Li-In alloy or indium (10 of
them have curves, 5 are fitted: Zhang 2018 C1-C2 and Zhang 2020 C1-C3, all with the solid electrolyte LGPS). Li-In sits about 0.6 V
above lithium, so their curves are about 0.6 V lower than those of the other cells (midpoints 1.27 to 1.47 V
against 2.04 V). The fit tool treats every voltage as measured against lithium and allows a common shift of
+-200 mV, so these five fits fail (misfit 99 to 172 mV, shift at the -200 mV edge). They were counted as "fitted
and not described": the earlier statements "LGPS cells are never described" and "polymer / solid cells are
described less often" were about the anode, not about the electrolyte.

**Corrections in the pipeline (done, 2026-11-27).**

- `scripts/lispan_spandb_fit.py` reads the temperature of each test (`test_temperature`) and prefers the
  room-temperature rate test by default (`--no-prefer-room-temperature` gives the old choice). The summary has the
  columns `test_temperature_C` and `room_temperature`. `anode_reference()` returns "Li-In" for a Li-In anode.
- New result folder `results/lispan/spandb_v5_rt` (made with `--update-from results/lispan/spandb_v5_final`): the
  168 cells whose chosen curves did not change are copied, He 2022 C1-C3 are refitted with their 22 degC test.
- The 8 cells without a room-temperature rate test stay in the folder, marked `room_temperature = False`. They are
  never "described". `report/spandb/analyze_spandb.py` leaves them and the 5 Li-In cells out of the statistics
  (`--all-temperatures` and `--all-anodes` keep them). 128 fitted cells remain, **54 described** (was 56 of 141).
- The model-free analyses of this note and of `docs/SPANDB_ROBUSTNESS.md` use room-temperature tests only, and the
  analyses of potentials use lithium-reference cells only.

| Statistic of the rate fits (`report/spandb/analysis_v5_rt.json`) | Before | Temperature rule | Temperature and anode rules |
|---|---|---|---|
| Fitted cells; described | 141; 56 | 133; 54 | 128; 54 |
| Polymer / solid: described of fitted | 3 of 16 | 2 of 11 | 2 of 6 |
| Odds of "described" per e-fold of loading | 0.30 (p 0.001) | 0.33 (p 0.002) | 0.34 (0.17-0.69; p 0.003; 93 cells) |
| LHCE odds ratio of "described" | 1.9 (p 0.23) | 2.8 (p 0.057) | 2.8 (1.0-7.9; p 0.057) |
| Polymer / solid odds ratio of "described" | 0.30 (p 0.08) | 0.31 (p 0.15) | 0.69 (p 0.63) |
| Ether, step-1 potential vs carbonate | +52 mV (p 0.03) | +47 mV (p 0.005) | +47 mV (14 to 80; p 0.005) |
| Polymer/solid, step-1 potential and Z_cell | +91 mV, +382 Ohm cm2 (3 cells) | not estimable (2 described cells) | not estimable |
| U0_2 against synthesis temperature | -0.25 mV per degC (p 0.03, 50 cells) | -0.19 (p 0.10, 49 cells) | -0.19 (p 0.10, 49 cells) |
| Pairs of described cells in the same paper | 24 | 23 (the He 2022 pair is gone) | 23 |

| Model-free result | Every temperature | Room temperature |
|---|---|---|
| Share of the capacity loss that is active material | 0.97 (136 series, 78 papers) | 0.97 (125 series, 74 papers) |
| Charge voltage moves opposite to the discharge voltage | 89 % of 409 changes | 90 % of 375 changes |
| Fitted Z vs charge-branch resistance, described cells | 0.85 (32 cells) | 0.79 (28 cells) |
| Sign of the fitted pair difference confirmed by the charge branch | 10 of 11 | 9 of 10 |
| Midpoint against sulfur content | +3.7 mV per wt % (p < 0.001) | +3.4 (p 0.009); with the anode rule +3.9 (p < 0.001) |
| Doped vs undoped, active material lost per 100 cycles | 2.8 vs 8.2 % (p 0.001) | 2.7 vs 7.9 % (p 0.002) |
| Carbonate vs other, active material lost per 100 cycles | 5.8 vs 7.2 % (p 0.18 by paper) | 5.2 vs 6.9 % (p 0.31 by paper) |
| Carbonate vs polymer/solid | 5.8 vs 11.7 % (p 0.004 by paper) | 5.2 vs 9.7 % (p 0.048 by paper) |

What changes with the two rules: the polymer / solid statements (fits and fade) lose their support, the He 2022
pair is removed, and the sulfur-content trend becomes cleaner. The other results do not change.

Not done: the five Li-In cells could be fitted after adding the Li-In potential to their voltage, but they are
solid-electrolyte cells that the liquid-electrolyte model does not represent, so they are left out. The per-cycle
network analysis (`docs/SPANDB_CYCLES.md`) was not rerun: of its 42 series with a trend only one (Jiang 2020 C6,
measured at -20 degC) is affected, and the claim that used those series is withdrawn.

### 3.14 A third classification error: the label of the material (found 2026-11-28)

Found while the test manuscript was written (`paper/spandb/`), when the dopants behind "doped SPAN" were listed.

- **What was wrong.** `dopant_of` (report/spandb/analyze_spandb.py) searched the dopant field, the label and the
  electrolyte text in lower case and took "none" only for an exact "none", "NR" or "NA". (i) Undoped controls written
  as "none (Te 0 wt%, x = 0)", "none reported" or "none (absence of TiO2)" were labelled "other", that is, doped.
  (ii) Seven cells were labelled Se or Te from words such as "carbonate-based" or "Se-free". (iii) The group "doped"
  always contained composites and catalysts (CNT, rGO, CoS2, TiO2), so the name was too narrow.
- **Rule now.** An entry that starts with none / NR / NA is "none" unless its text names a component kept in the
  material (CNT, graphene, coating, cross-linker, accelerator). Se and Te are matched as element symbols in the
  dopant field; the label is used only when the field is empty or NR and its first word carries the symbol. A metal
  selenide or telluride (CoSe2) is "other". Of the 831 materials: 618 none, 58 Se, 12 Te, 143 other. Test:
  `tests/test_spandb_material_label.py`.
- **Effect.** Of the 263 cycling series, 8 move from "doped" to unmodified (74 vs 189 instead of 82 vs 181), and 5 of
  the 141 fitted cells change their label. The comparison becomes 2.5 vs 7.9 % per 100 cycles (p = 0.0015, q =
  0.018) instead of 2.7 vs 7.9 % (p = 0.002, q = 0.027), and 11 of 11 papers instead of 10 of 10. The "unmodified"
  rows of the sulfur-content table change from +4.3 / +4.5 to +4.2 / +4.2 mV per wt %. Nothing else changes
  (`robustness_cycles.json`: only the models with the doping covariate, p 0.451 -> 0.436).
- **Wording.** "Doped SPAN fades more slowly" is replaced by "SPAN with a dopant or additive loses active material
  more slowly"; Se / Te doping alone is 2.9 % (p = 0.019 against unmodified SPAN) and does not pass the correction
  for 48 tests as a predictor of its own (q = 0.16).

## 4. Earlier statements, re-examined

| Earlier statement | Status |
|---|---|
| Carbonate cells keep their active sulfur (1.0 vs 5.4 % per 100 cycles) | **Withdrawn**: `docs/SPANDB_ROBUSTNESS.md` |
| Lost capacity is mostly lost sulfur | **Confirmed and stronger**: share 0.97 in 125 series, 74 papers |
| Some carbonate cells gain voltage (slow activation) | Reworded: the voltage of both branches rises during the first ~10 cycles in every electrolyte (3.2) |
| First discharge: +34 % capacity, -375 mV (fit-based) | Model-free: +32 % capacity, -269 mV in the mean discharge voltage; the charge branch moves 33 mV |
| The electrolyte acts through the resistance (7 pairs in rate tests) | Kept with 6 pairs: the charge branch confirms the sign in 9 of 10 testable pairs (3.5). The He 2022 pair is removed (measured at -10 degC; at 22 degC the carbonate cell is not described). In cycling the electrolyte also sets how much active material is kept (3.8) |
| Synthesis temperature lowers the step-2 potential (-0.25 mV per degC) | Weaker with the room-temperature rule (-0.19, p = 0.10). Refined: the model-free midpoint rises with the **sulfur content** (+3.9 mV per wt %, p < 0.001, 113 papers; strong across papers, weak within papers); temperature acts mainly through it (3.6) |
| Ether raises the first step by 52 mV; polymer/solid +382 Ohm cm2 | Ether: holds (+47 mV, p = 0.005), with the caveat of 3.9. **Polymer/solid: withdrawn** (two described cells at room temperature, 3.13) |
| LGPS cells are never described; polymer/solid cells are described less often | **Withdrawn**: the LGPS cells have a Li-In anode and their voltage is on another scale (3.13); without them 2 of 6 polymer/solid cells are described (odds ratio 0.69, p = 0.63) |
| Heavy cathodes are described less often | Kept (odds 0.34 per e-fold of loading, p = 0.003); the misfit also follows the capacity lost with the current (3.10) |
| Doped SPAN fades more slowly (2.7 vs 7.9 % per 100 cycles; 10 of 10 papers) | Kept with a broader name: SPAN with a dopant or additive, 2.5 vs 7.9 % (p = 0.0015), 11 of 11 papers; Se / Te alone 2.9 % (3.8, 3.14) |

## 5. Checks

These checks were run before the temperature rule, with the tests at every temperature (284 series), and before the
label rule of 3.14 ("doped" below is the earlier label).

- Registration with another optimizer (80 pairs): same stretch (median difference below 1e-8, 95th percentile
  0.028) and voltage loss (95th percentile 29 mV).
- Class comparison recomputed from first and last cycle only, with a compound rate: liquids 4.4 vs 5.3 % per 100
  cycles (p = 0.56 by paper); doped vs undoped 3.3 vs 7.3 (p = 0.015 by paper).
- Curves with `qc_status = ok` only (67 % of the series): same conclusions; doped vs undoped 3.5 vs 9.2 (p = 0.001
  by paper).
- Charge-branch result with other windows of normalized capacity (20-70 %, 5-90 %) and thresholds (10, 20, 40 mV):
  opposite moves in 87-90 % of the cycles.
- Simulated aged cells: the registration separates material loss from voltage loss (a cell with 60 % of its
  material and 278 mV of extra voltage loss has 51 % of its capacity; registration gives 0.601 and a balance
  remainder below 0.006).
- Temperature rule: every result of section 3 was computed with and without the tests that are not at room
  temperature (table in 3.13).
- Sulfur-content trend: eight versions of the test (table in 3.6).

## 6. Limits

- Published cells are the ones that work, and pairs are chosen by the authors to show an improvement.
- The stretch is "active material" only when the curve keeps its shape. It is not a measurement of sulfur.
- The midpoint is taken at one current and one cycle per cell; it removes a polarization that is equal on both
  branches, not one that differs between them.
- Screens with many tests: the weak rows of 3.8 can be chance.

## 7. Reproduce

```bash
export SPANDB=<folder with db/ and curves/>
python scripts/lispan_spandb_fit.py --spandb $SPANDB --network results/lispan_geo_runs/geo_v5_warm_s0/best.pt \
    --update-from results/lispan/spandb_v5_final --out results/lispan/spandb_v5_rt --workers 2   # 3 cells refitted
python report/spandb/make_spandb_figures.py --spandb $SPANDB --results spandb_v5_rt --tag v5_rt --range "0.08-3 C"
python report/spandb/analyze_spandb.py --spandb $SPANDB --results spandb_v5_rt --tag v5_rt --earlier spandb_v4ws_120
python report/explore/register_known_truth.py --workers 2   # 6 min, simulated cells
python report/explore/robustness_cycles.py                  # 7 min
python report/explore/explore_spandb.py                     # 40 s
python -m pytest tests/test_explore_register.py
```
