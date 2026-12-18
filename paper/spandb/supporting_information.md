<!-- Copy of the working document https://claude.ai/artifact/KNPRHm4YRhxJq388PGPsEt (tab "Supporting Information"), exported 2026-11-28. The working document is the version to edit; regenerate this copy after changes. -->

# Supporting Information

Mining the published voltage curves of Li–SPAN batteries with a physics-informed neural network and model-free curve registration. Test manuscript, draft 1.

## S1. Database of published Li–SPAN curves

**Scope.** The database covers experimental articles with SPAN electrodes tested against lithium metal, with any electrolyte. Variants of SPAN (doped, with catalysts, fibers or carbon hosts) are included and labelled. Reviews are registered, but no curve is taken from them, because their curves are copies of other works. Cells with sodium, potassium or magnesium anodes and cells without a lithium anode are registered as out of scope.

**Protocol.** The extraction followed a written protocol in five stages: inventory of the files and pairing of each article with its supporting information; classification of each publication from its figure captions; metadata of materials, electrodes, cells and tests; digitization of the curves; and quality control. It was carried out with a large-language-model assistant, and decisions not covered by the protocol were recorded in a decision log and applied to all publications. The rules that matter for the analysis are:

1. No value is invented or estimated. A value that is not in the article or its supporting information is recorded as not reported.
2. Every value has a provenance record (file, page, location and, for text, a short quote) and a status: reported, derived with its formula, or assumed.
3. Curves are extracted by code, never transcribed by hand, and each curve carries its extraction method and estimated error.
4. Ambiguities are recorded as flags and are not decided silently.

**Digitization.** The order of preference is numerical data supplied by the authors, vector paths of the figure in the PDF, and the rendered image (600 dpi or more, with curves separated by color). Axes are calibrated with at least two labelled ticks per axis. Each digitized curve is drawn over the original figure and inspected. Further checks compare the end capacity with the value stated in the text (within 5%), the order of the curves with current, the capacity with the theoretical capacity of sulfur, and the voltage with the stated window. A failed check adds a flag to the curve; it does not remove it.

**Table S1.** Content of the database and selection of the curves.

| Item | Count |
| --- | --- |
| Publications screened | 542 |
| Voltage–capacity curves of one electrode at two or more currents | 106 |
| Voltage–capacity curves at one current | 175 |
| Scalar values only | 17 |
| Reviews or out of scope | 244 |
| Publications with extracted data | 297 |
| Materials | 831 |
| Cells | 2,933 |
| Cells by electrolyte family: carbonate / dilute ether / LHCE / HCE / fluorinated / other or not reported | 1,231 / 587 / 265 / 86 / 55 / 709 |
| Digitized curves (discharge / charge) | 8,001 (4,203 / 3,798) |
| Extraction from vector paths / image / author data | 936 / 7,055 / 10 |
| Curves that passed all checks / flagged | 5,732 / 2,269 |
| Voltage against specific capacity, ten points or more | 7,317 |
| Of these, with a stated test temperature | 2,651 |
| Of these, at room temperature or without a stated temperature (discharge / charge) | 6,769 (3,559 / 3,210) |
| Cells with a lithium–indium anode (with curves / fitted) | 20 (10 / 5) |

**Selection rules.** Three rules define comparable data. They were introduced after errors were found (main text, Section 4).

- *Room temperature.* The temperature of a test is read from the notes of the test or from the temperature field of the cell. A test is used when its temperature is between 15 and 35 °C or is not stated. For the rate fits, the room-temperature test with the largest number of currents is chosen. Eight cells have no rate test at room temperature (tests at −20, 60 or 70 °C).
- *Voltage reference.* Cells whose anode is a lithium–indium alloy are excluded from the rate fits and from every analysis of potentials (midpoint, branch voltages). Analyses of changes inside one cell (fade, gap, resistance slopes) keep them.
- *Material label.* A SPAN is labelled from the dopant field of the materials table. An entry that begins with none, not reported or not applicable is unmodified, unless its text names a component that stays in the material (carbon nanotubes, graphene, a coating, a cross-linker or a vulcanization accelerator). Selenium and tellurium are matched as element symbols. A metal selenide or telluride is counted as another modifier. Of the 831 materials, 618 are unmodified, 70 contain selenium or tellurium, and 143 have another modifier.

## S2. Continuum model

The model is that of Simanjuntak et al. (ref 5 of the main text) in one dimension. The cathode occupies 0 ≤ y ≤ L and the separator the region up to the lithium foil, which is a planar boundary. The SPAN species have no transport and obey local balances:

```latex
\frac{\partial c_{S4}}{\partial t} = -\tfrac12 a r_1,\qquad
\frac{\partial c_{S3}}{\partial t} = \tfrac12 a (r_1 - r_2),\qquad
\frac{\partial c_{S2}}{\partial t} = \tfrac12 a (r_2 - r_3),\qquad
\frac{\partial c_{S1}}{\partial t} = \tfrac12 a (r_1 + r_3)
```

Here a is the specific surface of SPAN and rₘ the rate of step m per unit surface. The rates follow a Butler–Volmer law with activities of educts and products, and each step has an open-circuit potential that is linear in its reaction coordinate ζₘ:

```latex
r_m = k_{0,m}\left[a^{\mathrm{ed}}_m e^{-x_m} - \delta_m\, a^{\mathrm{prod}}_m e^{x_m}\right],\qquad
x_m = \frac{F}{2RT}\left(\phi_s - \phi_e - U_{0,m} + b_m \zeta_m\right)
```

The factor δₘ is 1 for a reversible step and 0 for an irreversible one. The S²⁻ released by steps 2 and 3 precipitates as Li₂S with a solubility product, and the Li₂S volume reduces the porosity and the active surface:

```latex
\frac{\partial \varepsilon_{\mathrm{Li_2S}}}{\partial t} = \frac{M_{\mathrm{Li_2S}}}{\rho_{\mathrm{Li_2S}}}\, a\, \varepsilon_{\mathrm{Li_2S}}\, r_{\mathrm{Li_2S}},\qquad
a = a_0 \left(\frac{\varepsilon_e}{\varepsilon_{e,0}}\right)^{1.5}
```

The ions in the electrolyte follow Nernst–Planck fluxes with effective diffusivities, and charge conservation couples the faradaic current to the ionic and electronic currents:

```latex
\frac{\partial (\varepsilon_e c_i)}{\partial t} = -\frac{\partial N_i}{\partial y} + s_i,\qquad
N_i = -D_i^{\mathrm{eff}}\frac{\partial c_i}{\partial y} - D_i^{\mathrm{eff}} c_i \frac{z_i F}{RT}\frac{\partial \phi_e}{\partial y},\qquad
\frac{\partial i_e}{\partial y} = F a\,(r_1 + r_2 + r_3) = -\frac{\partial i_s}{\partial y}
```

The cell voltage is the potential of the solid phase at the current collector minus the ohmic drop in a series resistance, E = φₛ(0) − Z I, with the lithium foil as the reference.

**Table S2.** Nominal parameters (validated cell of ref 5, as implemented).

| Parameter | Value |
| --- | --- |
| Cathode thickness; SPAN volume fraction; porosity | 100 µm; 0.0945; 0.87 |
| Separator of ref 5 | glass fibre, 618 µm, porosity 0.89 |
| Separator in the PINN with geometry | polyolefin, 25 µm, porosity 0.41, Bruggeman exponent 2.33 |
| Initial chain concentration; specific surface | 598 mol/m³; 10⁷ m⁻¹ |
| Step potentials U₀ | 2.20, 1.90, 1.66 V |
| Open-circuit slopes b | 0.30, 0.28, 0.62 V |
| Effective rate constants k₀ | 2.95, 2.39, 2.34 × 10⁻⁸ mol m⁻² s⁻¹ |
| Transfer coefficient | 0.5 |
| Electrolyte (1 M LiPF₆ in EC:DEC): salt diffusivity; transference number; conductivity | 2.52 × 10⁻¹⁰ m²/s; 0.1625; 0.796 S/m |
| Capacity | six electrons per S₄ chain, 1,254 mAh per g of sulfur |
| Model sulfur loading of the nominal cell | 0.77 mg/cm² |

**Choices where the source is ambiguous.** Reproducing the published curves required four choices. (i) The faradaic current includes step 1, which carries one third of the capacity. (ii) The rate constants printed in ref 5 put every step at equilibrium, whereas the published dependence on the rate requires the Tafel regime; three effective constants were fitted to the published curves (misfit 16 and 18 mV at 0.1 and 1 C). (iii) Step 3 is irreversible during discharge; its reverse term contradicts the published evolution of the species. (iv) The reference concentrations of S²⁻ follow from the published break points of the open-circuit curve. For the PINN, step 2 is also irreversible, the double layer is omitted, the current is ramped over 30 s and the transport properties of the electrolyte are constant.

**Geometry.** A cell with another cathode is obtained by changing the thickness L and by scaling the SPAN volume fraction with a factor f. The volume fraction of carbon and binder, the chain concentrations and the specific surface scale with f, so the chemistry per chain does not change. The same specific current gives the same C-rate. The porosity is 0.87 for f = 1 and 0.37 for f = 5.

**Finite-volume reference.** The equations are discretized with a cell-centred finite-volume method (40 cathode and 20 separator volumes) and integrated with a stiff implicit method. One discharge takes about 5 to 15 s on one CPU core.

## S3. Physics-informed neural network

**Inputs.** The networks take the position y, the time t scaled by the duration of the discharge, and the condition vector of Table S3. Each condition is mapped to the interval from −1 to 1 over its range. Time enters with Fourier features and two short-time features.

**Table S3.** Parameters of the PINN and of the fit. The first eight are inputs of the networks; the last three act analytically on the computed voltage.

| Parameter | Role | Range |
| --- | --- | --- |
| Discharge rate | input | 0.08–3 C |
| Potential of step 2 relative to step 1 | input, fitted | −0.15 to +0.28 V around the nominal value |
| Potential of step 3 relative to step 2 | input, fitted | −0.26 to +0.20 V around the nominal value |
| Slope multiplier of steps 1 and 2 | input, fitted | 0.5–1.6 |
| Slope multiplier of step 3 | input, fitted | 0.4–3.5 |
| Rate constant of step 1 (multiplier) | input, fitted | 0.1–100 |
| Cathode thickness | input, given | 20–200 µm |
| Factor of the SPAN volume fraction | input, given | 1–5 (porosity 0.87–0.37) |
| Common shift of the three potentials | analytic, fitted | ±0.2 V |
| Series resistance per electrode area | analytic, fitted | 0–2,000 Ω cm² |
| Utilization factor | analytic, fitted | set by the rate range |

For the irreversible steps 2 and 3 only the product of the rate constant and an exponential of the potential enters the model, so their rate constants are carried by the potentials. A common shift of the three potentials shifts the voltage, and a series resistance subtracts Z I; both are exact properties of the model and need no network input.

**Structure built into the networks.** Four fully connected networks (four hidden layers, 96 units, tanh) give the reaction extents, the distribution of the reaction rate, the salt concentration and the electrolyte potential.

- *Reaction extents.* Positive outputs Pₘ define the remaining fractions of the educts eₘ = exp(−λ T Pₘ), from which the extents follow in order, ξ₁ = 1 − e₁, ξ₂ = ξ₁ (1 − e₂), ξ₃ = ξ₂ (1 − e₃). Ordering, bounds and the initial state hold exactly.
- *Charge inventory.* The scale λ is solved at every time so that the charge stored in the extents equals the charge passed. Without this constraint, small errors of the extent equations accumulate over the discharge and appear as a voltage error in the last plateau.
- *Current.* A positive field distributes the total reaction rate over the cathode and is normalized so that the faradaic current integrates to the applied current.
- *Kinetics.* The local potential difference is the root of the sum of the three Butler–Volmer rates, so the kinetic relations hold exactly.
- *Electrolyte.* The salt concentration is a bounded deviation from its initial value, and the electrolyte potential satisfies the kinetics of the lithium anode by construction.

**Loss.** The loss contains the residuals of the three extent equations, Ohm’s law in the solid and in the electrolyte, the salt balance in cathode and separator with its flux conditions, and the total salt inventory. Groups of residuals are balanced by adaptive weights that equalize their gradient norms; the weights are frozen after 80,000 steps.

**Time window.** The duration of a discharge depends on all conditions. It is given by a small network (two hidden layers of 32 units) fitted to the cut-off times of 6,569 finite-volume discharges that cover the range of Table S3 (maximum error 2.4%, root-mean-square error 0.10%). The PINN is trained up to 95% of this duration. Data beyond the window are not used in a fit.

**Training.** Each step uses 1,536 collocation points in the cathode, 1,024 in the separator and 192 on the boundaries, resampled at every step. The optimizer is Adam with a learning rate that decays from 10⁻³ to 10⁻⁵ over 300,000 steps, in single precision on one CPU core (4.0 to 4.4 days per run). Four runs were made: two from random initialization and two started from the weights of the earlier PINN without geometry inputs. The checkpoint is selected on 24 reference discharges; 72 others are the test set (8 chemistries, 4 geometries and 3 rates in total).

**Table S4.** Error of the four runs against the finite-volume solver (root-mean-square error outside the steep end of the discharge).

| Run | Selection cases (24) | Test cases (72) | Worst test case | Shift of the end of discharge |
| --- | --- | --- | --- | --- |
| Warm start, seed 0 (used) | 0.64 mV | 4.52 mV | 21.8 mV | 0.24% |
| Warm start, seed 1 | 0.66 mV | 4.68 mV | 23.2 mV | 0.23% |
| Random start, seed 0 | 0.90 mV | 8.25 mV | 35.9 mV | 0.43% |
| Random start, seed 1 | 0.93 mV | 7.95 mV | 34.7 mV | 0.39% |

The error is set by the geometry and the rate. For the run that is used, the median error over the eight chemistries at 0.1, 0.5 and 2 C is 0.16, 0.15 and 0.23 mV for a 30 µm cathode with f = 2; 0.16, 0.23 and 2.8 mV for 100 µm with f = 1.5; 0.31, 2.1 and 11 mV for 60 µm with f = 4; and 0.49, 3.9 and 21 mV for 140 µm with f = 3 (Figure S1). The selection cases all have a low transport load, which is why the selection error is much smaller than the test error.

## S4. Fitting procedure

**Choice of curves.** The rules were written after the first 47 cells and then applied unchanged; the cells added later are described as often as the earlier ones (12 of 27 against 42 of 101).

1. The rate test at room temperature with the largest number of currents is used, with one discharge curve per current (the lowest cycle number available).
2. The first cycle is never used, because the first discharge of SPAN follows a different path (main text, Section 3.7).
3. Over the common capacity range the mean voltage must fall with the current (tolerance 25 mV). A curve that violates this order is dropped; it is usually the slowest step of a rate test, which still contains the changes of the first cycles.
4. Partial curves, whose points start beyond 15% of the end capacity, are dropped when two complete curves remain.
5. The model is fitted to the slowest and the fastest current that the rate range of the PINN accepts. All other currents are predicted.
6. Predictions are scored only inside the time window of the PINN.

**Capacity basis and utilization.** Capacities and currents are used per mass as published (sulfur, SPAN, or sulfur plus selenium). The utilization factor is the ratio of the capacity of the cell to the capacity of the model per gram. The model cell carries the real current density of the published cell, computed from the reported loading.

**Geometry.** The sulfur loading is taken from the publication (95 of the 128 cells). For the other cells a typical loading is assumed and the fit is repeated at half and at twice that loading. The cathode thickness is used when reported (14 cells). Otherwise the factor of the SPAN volume fraction is set to 3 (porosity 0.62), the thickness follows from the loading, and the fit is repeated with factors of 2 and 4. The spread of these refits is added in quadrature to the uncertainty of each parameter.

**Least squares.** The fit minimizes the voltage residuals at 80 points per curve, uniformly spaced in capacity up to 90% of the end capacity, with equal weight for each curve and bounds on all parameters (Table S3). It starts from the centre of the parameter range, from seven points of a Latin hypercube and from a start derived from the data (utilization from the capacity of the slowest curve). A penalty keeps the data inside the time window of the PINN; without it some fits ended in a second minimum with a low utilization and a displaced third step.

**Uncertainty.** The standard deviation of each parameter combines the linearized value from the fit, the error floor of the PINN from the test of Section S5 (utilization 0.15%, relative potentials 1.1 and 3.5 mV, slope multipliers 0.6% and 0.5%, rate constant 3.7%, common shift 1.5 mV, resistance 2.2 Ω cm²) and the spread of the geometry refits. It does not include the error of the model itself, so a significant difference between two cells is a difference of effective parameters.

**Flags.** Each fit carries flags for a misfit above 15 mV, a parameter at the edge of its range, a curve at the edge of the rate range, data beyond the time window, a poorly identified parameter, a second solution that fits as well, a transport load above 0.006 A/m, and a cell outside the trained range (above 0.03 A/m).

**Described cells.** A cell is called described when (i) the root-mean-square misfit of the two calibration curves is at most 25 mV, (ii) every blind prediction at a current between the two calibration currents is within 25 mV, (iii) the finite-volume solver, run at the fitted parameters, agrees with the PINN within 5 mV, and (iv) the utilization factor is at most 1.6. For the described cells the median difference between solver and PINN is 1.4 mV.

**Cycle fits.** For a cycling series, the chemistry parameters, the resistance and the cathode thickness are those of the rate fit of the cell. Each cycle has two free parameters, the utilization factor and the common potential shift, and the SPAN volume fraction of the model cell is scaled with the utilization, so that the model carries the real current density on the remaining active material. A cycle is accepted when its misfit is at most 25 mV and its current is inside the rate range. The reference is the first accepted cycle after the first cycle. Trends per 100 cycles are least-squares slopes over the reference and the later accepted cycles of series that span at least 20 cycles.

## S5. Tests with simulated cells of known parameters

**Rate fits.** Discharges of 20 cells were simulated with the finite-volume solver: four sets of chemistry parameters in five cells with a polyolefin separator (100 µm with f = 1; 30 µm, f = 2; 67 µm, f = 3; 75 µm, f = 4; 140 µm, f = 3; loadings from 0.46 to 3.22 mg of sulfur per cm²). The true utilization is 1, the true common shift 0 and the true resistance 20 Ω cm². The curves were converted to specific capacity and specific current and fitted at 0.2 and 2 C exactly as literature cells, with blind predictions at 0.5 and 1 C. Table S5 gives the errors without noise (Figure S2).

**Table S5.** Root-mean-square error of the recovered parameters over the 20 simulated cells.

| PINN | Step 1 | Step 2 | Step 3 | Rate constant | Utilization | Resistance | Misfit | Blind predictions |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| With the true geometry | 1.5 mV | 2.0 mV | 4.6 mV | 3.7% | 0.15% | 2.2 Ω cm² | 0.1–2.0 mV | ≤ 2.4 mV |
| With the loading only (f = 3 assumed) | 3.3 mV | 1.9 mV | 5.2 mV | 6.7% | 0.13% | 5.8 Ω cm² | 0.3–2.0 mV | ≤ 1.4 mV |
| Trained for one fixed cell geometry | 12.7 mV | 16.0 mV | 51.7 mV | 74% | 3.3% | 13.5 Ω cm² | 2.6–16.9 mV | ≤ 15.7 mV |

The PINN trained for one geometry shifts the potential of step 2 by −9 to −15 mV and the rate constant by −17 to −29% in the cells of 67 to 140 µm, and it fails on the thin, light cell (misfit 16 mV, resistance at zero). With the true geometry the mean error of the step-2 potential is within about 1 mV and that of the rate constant within 5% in every cell. The offset of the PINN at high transport load goes into the resistance (+2.4 to +3.1 Ω cm²) and the common shift (+2.6 mV at 140 µm).

**Cycle fits.** Aged cells were simulated in three geometries (30 µm, f = 2; 67 µm, f = 3; 140 µm, f = 3), with three sets of chemistry parameters, at 0.5 and 1 C. A fraction of the SPAN was made inactive at constant porosity (90, 75 and 60% left) while the series resistance grew from 20 to 30, 50 and 80 Ω cm². One further state has a kinetic loss instead (75% left, rate constant of step 1 halved, no resistance growth). Each state was fitted as a published cycle, with the chemistry fixed at its fresh values (Figure S6).

**Table S6.** Recovery of the imposed changes by the cycle fit.

| Variant of the fit | Error of the active fraction | Recovered share of the voltage loss | Misfit | State with a kinetic loss |
| --- | --- | --- | --- | --- |
| Model cell scaled with the utilization (used) | ≤ 0.004 | 0.93–0.99 | ≤ 2.2 mV | misfit 6.5–15 mV |
| Geometry of the rate fit kept | ≤ 0.002 | 0.62–0.67 | ≤ 2.1 mV | misfit 6.7–15 mV |
| Scaled, rate constant also free | ≤ 0.007 | 0.89–0.99 | ≤ 1.6 mV | rate constant recovered (0.47–0.50), misfit 0.1–1.5 mV |
| Scaled, chemistry wrong by about one standard deviation | ≤ 0.013 | 0.92–1.04 | ≤ 3.9 mV | misfit 8–17 mV |

The loss of active material and the growth of the polarization are recovered from one curve per cycle. An error of the chemistry of the cell does not bias the changes. A kinetic loss is not hidden: the two-parameter fit then misfits by 6 to 15 mV.

**Curve registration.** The same simulated aged states (54 in total: three geometries, three chemistries, two currents, three levels of ageing) were analyzed by registration on the fresh curve. The capacity scale is within 0.010 of the true active fraction. The registered voltage loss is 1.05 to 2.7 times the part caused by the resistance (median 1.26), because it also contains the kinetic cost of the same current on less active material. For the state with a kinetic loss and no resistance growth, the registration returns a capacity scale of 0.75–0.81 and a voltage loss of 16–55 mV. A cell with 60% of its material and 278 mV of additional voltage loss retains 51% of its capacity; the registration gives 0.601 with a balance remainder below 0.006.

## S6. Curve registration and model-free measures

**Registration.** A discharge curve Vₙ(q) is compared with a reference curve of the same cell, test and current. The curve is sampled at 80 points between 5% and 90% of its own end capacity. For a trial capacity scale s, the reference is evaluated at q/s, the shift δ is the mean difference, and the cost is the root-mean-square difference after removing δ. The scale is found on a logarithmic grid from 0.25 to 1.8 and refined by a golden-section search. At least 70% of the points must fall inside the capacity range of the reference. Figure S5 illustrates the two operations.

**Capacity balance.** Let x be the fraction of the reference capacity at which the reference curve, lowered by δ, reaches the end voltage of the later curve. The two numbers then predict the capacity that is left, relative to the reference:

```latex
\frac{Q_n}{Q_\mathrm{ref}} \approx s\,x,\qquad
1 - \frac{Q_n}{Q_\mathrm{ref}} = \underbrace{(1 - s)}_{\text{active material}} + \underbrace{s\,(1 - x)}_{\text{voltage loss}} + \text{remainder}
```

The share of the capacity loss attributed to active material is (1 − s) divided by the measured loss. The remainder measures what the two numbers do not explain. Its median is 0.00 (quartiles −0.01 and +0.01) when the reference is cycle 10 or later, and −0.10 when the reference is cycle 2 or 3.

**Series.** A cycling series is a set of discharge curves of one test at one known current with a reference at cycle 10 or later and at least one later cycle. Curves with a registration misfit above 25 mV are not used. At room temperature there are 273 such series (253 cells, 128 publications, 575 later cycles, median misfit 7.2 mV); 263 of them span at least 20 cycles and enter the rates per 100 cycles, which are least-squares slopes.

**Checks.** A different optimizer gives the same capacity scale (95th percentile of the difference 0.028). With curves that passed all quality checks only (67% of the series) the conclusions are the same. These two checks were run before the temperature rule. Other choices of the reference cycle (2, 5 or 20) give the same answer for the comparison of electrolyte classes.

**Mean voltages, midpoint and gap.** The mean voltage of a branch is taken between 10% and 80% of its own end capacity; it does not change when only active material is lost. For a cycle with both branches, the midpoint is the average of the charge and discharge mean voltages and the gap is their difference. For the relation with the sulfur content, each cell contributes one value, at its slowest current and at a cycle between 5 and 50. In the analysis of the branches during cycling, a change counts when the mean discharge voltage differs by 20 mV or more from the reference cycle; thresholds of 10 and 40 mV and other capacity windows gave 87–90% of opposite moves in a check made before the temperature rule.

**Resistance from rate tests.** The slope of the mean charge voltage against the current density over the currents of a rate test gives the charge-branch resistance. The gap at zero current is obtained by extrapolating the gap linearly in the current density.

## S7. Statistics

Cells of one publication share the laboratory, the materials and the purpose of the study, so the publication is the unit of inference.

- *Continuous outcomes* (fitted parameters, midpoint potential): linear mixed models with a random intercept per publication. The tables give the fixed effect with its 95% interval.
- *Binary outcome* (described or not): logistic regression with generalized estimating equations and the publication as the cluster. Proportions are given with Wilson intervals.
- *Rates per 100 cycles* are skewed, so they are converted to normal scores before a mixed model. Two groups are also compared with a Mann–Whitney test on the median of each publication, and with a permutation test in which the group labels are exchanged between publications.
- *Intervals of medians* come from resampling publications with replacement.
- *Pairs inside a publication* are compared at the last common cycle, at the same current and reference cycle, and summarized with sign tests over publications.
- *Screens.* The search for factors associated with fade tested 16 predictors (14 properties of the cells and two descriptors of the test) against three outcomes. The 48 p-values are reported with Benjamini–Hochberg q-values.

The analysis was exploratory. The rules for the choice of curves and the criteria for a described cell were written on the first 47 cells and then applied unchanged, apart from the selection rules of Section S1, which were added later. The hypotheses about electrolytes and materials were not fixed in advance.

## S8. Supplementary tables of results

**Table S7.** Fitted and described cells by electrolyte class (128 cells with a rate test at room temperature and a lithium reference).

| Electrolyte class | Fitted cells (publications) | Fitted within 25 mV | Described | Share described (95% interval) |
| --- | --- | --- | --- | --- |
| Carbonate | 62 (40) | 50 | 26 | 42% (30–54) |
| Dilute ether | 30 (22) | 18 | 14 | 47% (30–64) |
| LHCE | 9 (5) | 8 | 6 | 67% (35–88) |
| HCE | 3 (2) | 2 | 1 | 33% (6–79) |
| Fluorinated | 5 (3) | 3 | 2 | 40% (12–77) |
| Other liquid | 10 (7) | 6 | 3 | 30% (11–60) |
| Polymer or solid | 6 (5) | 5 | 2 | 33% (10–70) |
| Not reported | 3 | 2 | 0 |  |
| All | 128 (69) | 94 | 54 | 42% |

Odds ratios of being described (logistic regression clustered by publication, carbonate as reference): LHCE 2.8 (1.0–7.9, p = 0.057); polymer or solid 0.69 (0.16–3.1, p = 0.63); sulfur loading 0.34 per e-fold (0.17–0.69, p = 0.003, 93 cells). By quartile of loading (95 cells): 15 of 24 below 0.64 mg/cm², 11 of 23 from 0.64 to 1.00, 11 of 24 from 1.00 to 1.83 and 3 of 24 above 1.83.

**Table S8.** Fitted parameters of the 54 described cells by electrolyte class: value for carbonate and difference of the other classes (mixed model with a random intercept per publication; 95% interval and p-value). The last two columns are the standard deviations between publications and between cells of one publication.

| Parameter | Carbonate | Dilute ether | LHCE | Other liquid | Between | Within |
| --- | --- | --- | --- | --- | --- | --- |
| Step 1 potential (mV) | 2,182 | +47 (14 to 80; 0.005) | +25 (−26 to 76; 0.34) | +10 (−63 to 82; 0.80) | 1 | 61 |
| Step 2 potential (mV) | 1,978 | +12 (−34 to 58; 0.61) | −3 (−68 to 61; 0.92) | −2 (−85 to 81; 0.96) | 16 | 67 |
| Step 3 potential (mV) | 1,636 | −23 (−111 to 66; 0.61) | −96 (−213 to 21; 0.11) | −124 (−277 to 29; 0.11) | 97 | 90 |
| Cell resistance (Ω cm²), 41 cells | 47 | +46 (−15 to 108; 0.14) | +67 (−6 to 140; 0.07) | too few cells | 64 | 44 |

**Table S9.** Pairs of described cells with the same cathode in the same publication that differ in the electrolyte or an additive. Differences are cell B minus cell A. The last two columns are model-free resistances from the slopes of the mean charge and discharge voltages against the current density.

| Publication | Cell A | Cell B | Fitted resistance (Ω cm²) | Ratio to its uncertainty | Charge branch (Ω cm²) | Discharge branch (Ω cm²) |
| --- | --- | --- | --- | --- | --- | --- |
| Li 2017, cathode 1 | LiTFSI in DOL:DME | LiPF₆ in carbonates | +21 | 3.6 |  |  |
| Li 2017, cathode 2 | LiTFSI in DOL:DME | LiPF₆ in carbonates | −418 | −39 |  |  |
| Chen 2018 | LiFSI in EMC:FEC | LiPF₆ in EMC:FEC | +20 | 5.2 | +2 | +2 |
| Chen 2018 | LiFSI in EMC:FEC | LiFSI in EMC | +70 | 19 | +19 | +24 |
| Chen 2018 | LiPF₆ in EMC:FEC | LiFSI in EMC | +50 | 13 | +17 | +22 |
| Li 2018 | LiPF₆ in EC:DMC | with TMSP and VC | 0 | 0.0 |  | −71 |
| Chen 2019 | LiTFSI in DOL:DME with LiNO₃ | LiPF₆ in EC:DMC | −32 | −7.1 | −10 | −15 |
| Chen 2020 | LiTFSI in DOL:DME with LiNO₃ | with a redox mediator | −33 | −3.6 | −44 |  |
| Liu 2022 | LiFSI in an ionic liquid | with a fluorobenzene diluent | +7 | 1.8 |  |  |
| Guo 2024 | LiPF₆ in EC:DEC | with 2-FP and LiDFBOP | −44 | −12 | −15 | −21 |
| Wu 2023 | LiTFSI in DOL:DME with LiNO₃ | with Li₂Se | −164 | −16 |  |  |
| Chen 2024 | LiFSI 1.5 m with diluent (LHCE) | LiFSI 3.0 m (HCE) | +114 | 20 | +253 | +198 |
| Liu 2024 | LiFSI in dibutoxyethane | LiFSI in dipropyl ether | +17 | 5.0 |  |  |
| Qin 2024 | LiFSI in DEE | LiFSI in DEE:ETFE | +4 | 1.2 | −28 | −17 |
| Qin 2024 | LiFSI in DEE | LiFSI in DEE:ETFE with an ionic liquid | −17 | −4.4 | −51 | −29 |
| Qin 2024 | LiFSI in DEE:ETFE | with an ionic liquid | −22 | −5.5 | −22 | −12 |

The fitted difference and the charge-branch difference have the same sign in 9 of the 10 pairs with charge curves (rank correlation 0.70, p = 0.025), and the fitted and the discharge-branch difference in 8 of 9 (0.82, p = 0.007). For Li 2017 the common potential shift is at the edge of its range, and for Chen 2020 the rate constant is at the edge of its range and the fits are not unique; these pairs are not interpreted.

**Table S10.** Slope of the midpoint potential against the sulfur content of SPAN in eight versions of the test.

| Version | Slope (mV per wt %) | Sample |
| --- | --- | --- |
| All cells | +3.9 (2.2 to 5.6) | 246 cells, 113 publications |
| SPAN without dopant or additive | +4.2 (2.4 to 6.0) | 194 cells, 92 publications |
| Sulfur content between 35 and 55 wt % | +4.4 (2.3 to 6.5) | 222 cells, 105 publications |
| Without 5 cells with a midpoint below 1.8 V | +3.8 (2.8 to 4.8) | 241 cells, 112 publications |
| Midpoint between 1.9 and 2.2 V only | +2.5 (1.6 to 3.3) | 231 cells, 111 publications |
| Medians per publication, robust line | +3.7 (2.5 to 4.9); rank correlation 0.49 | 113 publications |
| Medians per publication, SPAN without dopant or additive | +4.2 (2.7 to 5.8); rank correlation 0.44 | 92 publications |
| Inside publications with several sulfur contents | +3.0 ± 1.4 (p = 0.04); positive in 13 of 26 | 72 cells, 26 publications |

Median midpoint by sulfur content: 1.955 V below 35 wt % (21 cells), 2.015 V at 35–40 (23), 2.038 V at 40–45 (97), 2.057 V at 45–50 (84) and 2.061 V above 50 (21). In the smaller sample of rate tests at the slowest current, both the synthesis temperature and the sulfur content are significant in a joint model (−0.40 mV per °C, p = 0.007; +5.2 mV per wt %, p = 0.003; 72 cells), so an effect of the temperature of its own is not excluded.

**Table S11.** Fade by electrolyte class from curve registration (263 series that span at least 20 cycles, reference at cycle 10 or later; medians per 100 cycles).

| Electrolyte class | Series (publications) | Active material lost | Capacity lost | Additional voltage loss | Median length (cycles) |
| --- | --- | --- | --- | --- | --- |
| Carbonate | 135 (76) | 5.2% | 7.1% | 43 mV | 100 |
| Dilute ether | 49 (27) | 6.7% | 10.6% | 42 mV | 90 |
| LHCE | 32 (14) | 6.3% | 8.0% | 45 mV | 50 |
| HCE | 6 (6) | 5.5% | 7.9% | 71 mV | 90 |
| Fluorinated | 3 (2) | 1.1% | 1.0% | 59 mV | 63 |
| Other liquid | 17 (10) | 5.2% | 5.8% | 15 mV | 150 |
| Polymer or solid | 18 (10) | 9.7% | 12.3% | 43 mV | 190 |
| Not reported | 3 (2) | 30.7% | 32.8% | 126 mV | 60 |

Carbonate against all other classes: active material 5.2% and 6.9% (p = 0.34 by series, 0.31 by publication, 0.58 with permuted labels); capacity 7.1% and 7.4% (p = 0.47 by publication); voltage loss 43 and 42 mV (p = 0.76). Liquid electrolytes only: 5.2% and 5.4% (p = 0.77 by publication). Loss at 100 cycles after the reference: 3.7% and 4.1% (p = 0.95). By length of the test, the median loss of active material per 100 cycles is 8.8% for 20–60 cycles (77 series), 7.3% for 60–150 (85), 4.7% for 150–400 (69) and 2.1% above 400 (32). The share of the capacity loss that is active material is 0.99 for carbonate (59 series), 0.96 for dilute ether (26), 0.86 for LHCE (14), 0.86 for other liquids (7) and 0.91 for polymer or solid electrolytes (14).

**Table S12.** Screen of factors against the rates per 100 cycles (263 series, 124 publications). Each entry is the standardized slope of a mixed model on normal scores, with its p-value; q is the false-discovery-rate value over the 48 tests, given when it is below 0.2.

| Factor | Series | Active material lost | Capacity lost | Additional voltage loss |
| --- | --- | --- | --- | --- |
| Length of the test (log) | 263 | −0.23, p < 0.001 (q 0.01) | −0.34, p < 0.001 (q 0.00) | −0.32, p < 0.001 (q 0.00) |
| Dopant or additive in the SPAN | 263 | −0.47, p = 0.001 (q 0.02) | −0.43, p = 0.004 (q 0.04) | −0.30, p = 0.047 (q 0.17) |
| Sulfur content | 201 | +0.16, p = 0.035 (q 0.16) | +0.15, p = 0.054 (q 0.17) | +0.08, p = 0.29 |
| Selenium or tellurium | 263 | −0.43, p = 0.037 (q 0.16) | −0.37, p = 0.073 | −0.40, p = 0.051 (q 0.17) |
| Synthesis temperature | 218 | −0.17, p = 0.052 (q 0.17) | −0.12, p = 0.16 | −0.22, p = 0.008 (q 0.06) |
| Polymer or solid electrolyte | 263 | +0.45, p = 0.11 | +0.49, p = 0.077 | +0.11, p = 0.70 |
| Lithium thickness (log) | 89 | −0.18, p = 0.12 | −0.26, p = 0.027 (q 0.14) | −0.27, p = 0.022 (q 0.13) |
| Year of publication | 263 | +0.11, p = 0.16 | +0.09, p = 0.21 | +0.09, p = 0.23 |
| Specific current (log) | 118 | +0.13, p = 0.16 | +0.10, p = 0.29 | −0.05, p = 0.63 |
| Reference cycle (log) | 263 | +0.09, p = 0.27 | −0.04, p = 0.61 | −0.22, p = 0.004 (q 0.04) |
| Carbonate electrolyte | 263 | −0.11, p = 0.44 | −0.09, p = 0.52 | −0.04, p = 0.77 |
| Dilute ether electrolyte | 263 | +0.09, p = 0.60 | +0.10, p = 0.58 | −0.05, p = 0.76 |
| Sulfur loading (log) | 182 | −0.04, p = 0.61 | −0.01, p = 0.89 | +0.12, p = 0.13 |
| Areal current (log) | 110 | +0.05, p = 0.62 | −0.03, p = 0.78 | −0.01, p = 0.92 |
| Electrolyte to sulfur ratio (log) | 93 | +0.05, p = 0.66 | +0.05, p = 0.64 | −0.08, p = 0.48 |
| Cell temperature | 101 | +0.03, p = 0.84 | −0.02, p = 0.89 | −0.01, p = 0.96 |

**Table S13.** Loss of active material for modified and unmodified SPAN, and pairs of cells inside publications.

| Group | Series (publications) | Active material lost per 100 cycles (quartiles) | p against unmodified | p, adjusted | p, medians per publication |
| --- | --- | --- | --- | --- | --- |
| Unmodified SPAN | 189 (97) | 7.9% (1.3 to 20.5) |  |  |  |
| Any dopant or additive | 74 (40) | 2.5% | 0.0015 | 0.0014 | 0.0055 |
| Selenium or tellurium | 37 (19) | 2.9% (−2.0 to 10.6) | 0.019 | 0.008 | 0.035 |
| Other modifier | 37 (21) | 2.4% (−0.1 to 8.6) | 0.016 | 0.027 | 0.032 |

The adjusted model contains the length of the test, the reference cycle and an indicator for polymer or solid electrolytes. The median length of the tests is 90 cycles for unmodified SPAN and 140–150 cycles for the modified groups.

| What differs inside the publication | Pairs (publications) | Gap in capacity at the last common cycle | Share of the gap that is active material |
| --- | --- | --- | --- |
| Electrolyte, same cathode | 24 (13) | 23 points | 0.99 |
| Additive, same cathode | 10 (8) | 21 points | 1.05 |
| SPAN material, same electrolyte | 30 (21) | 7 points | 1.05 |
| Modified against unmodified SPAN, same electrolyte | 14 (11) | 7.4 points; modified better in 11 of 11 publications |  |

The 11 publications with a modified and an unmodified SPAN in the same electrolyte use selenium or tellurium (3) and reduced graphene oxide, black phosphorus, TiO₂, iodine, MoS₂, a polydopamine coating, boric acid and FeS₂ (8). A third sample does not show the association: for the capacity retention stated in the text of 63 publications (158 cells), a mixed model with the length of the test gives no significant effect of a dopant or additive (p = 0.19) nor of the carbonate class (p = 0.64).

**Table S14.** Effect of the corrections of selection and classification (main text, Section 4).

| Result | Before | After the temperature and anode rules |
| --- | --- | --- |
| Fitted cells; described cells | 141; 56 | 128; 54 |
| Polymer or solid: described of fitted | 3 of 16 | 2 of 6 |
| Odds of described per e-fold of loading | 0.30 (p = 0.001) | 0.34 (p = 0.003) |
| Odds ratio of described, LHCE | 1.9 (p = 0.23) | 2.8 (p = 0.057) |
| Odds ratio of described, polymer or solid | 0.30 (p = 0.08) | 0.69 (p = 0.63) |
| Dilute ether, step 1 potential against carbonate | +52 mV (p = 0.03) | +47 mV (p = 0.005) |
| Polymer or solid, step 1 potential and resistance | +91 mV, +382 Ω cm² (3 cells) | not estimable (2 cells) |
| Step 2 potential against synthesis temperature | −0.25 mV per °C (p = 0.03) | −0.19 mV per °C (p = 0.10) |
| Share of the capacity loss that is active material | 0.97 (136 series) | 0.97 (125 series) |
| Charge voltage moves opposite to the discharge voltage | 89% of 409 changes | 90% of 375 changes |
| Fitted against charge-branch resistance, described cells | 0.85 (32 cells) | 0.79 (28 cells) |
| Midpoint against sulfur content | +3.7 mV per wt % | +3.9 mV per wt % |
| Carbonate against other, active material lost per 100 cycles | 5.8% and 7.2% (p = 0.18) | 5.2% and 6.9% (p = 0.31) |

| Result | Before | After the correction of the material label |
| --- | --- | --- |
| Modified against unmodified SPAN, active material lost per 100 cycles | 2.7% and 7.9% (82 and 181 series; p = 0.002) | 2.5% and 7.9% (74 and 189 series; p = 0.0015) |
| Publications in which the modified SPAN retains more | 10 of 10 | 11 of 11 |
| Sulfur-content slope, SPAN without dopant or additive | +4.3 mV per wt % (186 cells) | +4.2 mV per wt % (194 cells) |
| Midpoint of selenium or tellurium SPAN against unmodified | −27 mV (p = 0.13 by publication) | −30 mV (p = 0.10 by publication) |

## S9. Supplementary figures

The panels are those produced by the analysis scripts; labels such as “network” (the PINN), “paper” (publication) and “SPAN-DB” (the database) will be harmonized with the text in a later version.

&#91;image: Error of the PINN against the transport load, along the discharge and during training\]

![Figure S1](figures/figS1_pinn_errors.png)

**Figure S1.** Error of the PINN against the finite-volume solver. (a) Error of the 96 reference discharges against the transport load for the four training runs; the band marks the fitted literature cells. (b) Error along the discharge for four cathodes at 2 C (solid lines) and 0.5 C (dotted lines), nominal chemistry. (c) Mean error during training for the test cases (solid lines) and the selection cases (dashed lines).

&#91;image: Errors of four recovered parameters in simulated cells of five geometries for three versions of the PINN\]

![Figure S2](figures/figS2_known_truth.png)

**Figure S2.** Recovery of known parameters in 20 simulated cells fitted at 0.2 and 2 C: error of the step-2 potential, the rate constant of step 1, the cell resistance and the common potential shift, for five cathodes. Grey: PINN trained for one fixed geometry; dark red: PINN with the true geometry; orange: PINN with the loading only. Bars are means over four chemistries.

&#91;image: Four examples of fitted rate tests from the database\]

![Figure S3](figures/figS3_example_fits.png)

**Figure S3.** Examples of fits of published rate tests, labelled as in the database. Dots are digitized data, solid lines the fits of the two calibration currents and dashed lines blind predictions. The cell in dilute ether with a misfit of 71 mV is an example that the model does not describe.

&#91;image: Error of the blind predictions against the misfit of the calibration curves\]

![Figure S4](figures/figS4_blind_predictions.png)

**Figure S4.** Error of the blind predictions against the misfit of the two calibration curves, for all 141 fitted cells before the selection rules of Section S1. Filled symbols are predictions at currents between the two calibration currents and open symbols predictions outside them.

&#91;image: Schematic of the curve registration: horizontal compression and vertical shift of a reference curve\]

![Figure S5](figures/figS5_registration_schematic.png)

**Figure S5.** Illustration of the curve registration with schematic curves. Left: the reference curve is compressed along the capacity axis to 80% of its capacity scale. Right: the compressed curve is shifted down by 50 mV. The compression represents the loss of accessible active material and the shift the additional voltage loss.

&#91;image: Recovered against true active sulfur and polarization growth in simulated aged cells\]

![Figure S6](figures/figS6_cycle_known_truth.png)

**Figure S6.** Cycle analysis with the PINN on simulated aged cells with known loss of active sulfur and known growth of the resistance (three geometries, three sets of chemistry parameters, two currents). The lines mark perfect recovery.

&#91;image: First cycle: ratio of the first to the second discharge capacity, and voltage change of both branches from cycle 1 to cycle 2\]

![Figure S7](figures/figS7_first_cycle.png)

**Figure S7.** First cycle. Left: ratio of the first to the second discharge capacity for cells with and without LiNO₃ in the electrolyte. Right: change of the mean discharge and charge voltages from the first to the second cycle for 121 cells with both branches.

&#91;image: Capacity and capacity scale at five times the slowest current, and PINN misfit against that capacity\]

![Figure S8](figures/figS8_rate_tests_model_free.png)

**Figure S8.** Rate tests without a model. Left: capacity and capacity scale at five times the slowest current, relative to the slowest current. Right: misfit of the PINN fit against the relative capacity at five times the slowest current (94 cells; rank correlation −0.39); the dashed line is the 25 mV criterion.

&#91;image: Carbonate against other electrolytes in the 42 series of the PINN analysis and in all 263 series\]

![Figure S9](figures/figS9_network_subset.png)

**Figure S9.** Loss of active material per 100 cycles for carbonate and other electrolytes in the 42 series analyzed with the PINN and in the 263 series analyzed by curve registration.

&#91;image: Difference in the loss of active material between another liquid electrolyte and carbonate in 13 publications\]

![Figure S10](figures/figS10_same_publication_carbonate.png)

**Figure S10.** Publications that cycle a carbonate and another liquid electrolyte: difference in the loss of active material per 100 cycles, other electrolyte minus carbonate (13 publications).

&#91;image: Loss of active material for modified and unmodified SPAN, and 14 pairs inside publications\]

![Figure S11](figures/figS11_doped_pairs.png)

**Figure S11.** Modified and unmodified SPAN. Left: loss of active material per 100 cycles for the 74 series with a dopant or additive in the SPAN and the 189 series without. Right: difference in the active material retained at the last common cycle for the 14 pairs of a modified and an unmodified SPAN in the same publication and electrolyte.

## S10. Reproducibility

Every number of the manuscript is produced by scripts of the project repository from the fit results and the derived tables. The database is needed for the rate fits, the cycle fits and the three analysis scripts; the scripts that draw the panels and the figures need only the derived tables.

| Step | Script | Output |
| --- | --- | --- |
| Design of simulations and time window | `scripts/lispan_geo_design.py` | `configs/lispan_geo_design_v5.json` |
| Training of the PINN | `scripts/lispan_geo_train.py` with `configs/lispan_geo_v5.json` | `results/lispan_geo_runs/geo_v5_warm_s0/best.pt` |
| Test with known parameters | `scripts/lispan_geo_known_truth.py` | `results/lispan/geometry/known_truth_v5_0.2+2.json` |
| Rate fits of the database | `scripts/lispan_spandb_fit.py` | `results/lispan/spandb_v5_rt/` |
| Statistics of the rate fits | `report/spandb/analyze_spandb.py` | `report/spandb/analysis_v5_rt.json` and `.csv` |
| Cycle fits with the PINN and their test | `scripts/lispan_spandb_cycles.py`, `scripts/lispan_cycle_known_truth.py`, `report/cycles/analyze_cycles.py` | `results/lispan/cycles/`, `report/cycles/cycles_v5_all.json` |
| Curve registration, charge curves, midpoint, first cycle, screen of factors | `report/explore/explore_spandb.py` | `report/explore/explore_spandb.json`, `report/explore/tables/` |
| Electrolyte classes in the full database | `report/explore/robustness_cycles.py` | `report/explore/robustness_cycles.json` |
| Registration on simulated aged cells | `report/explore/register_known_truth.py` | `report/explore/register_known_truth.json` |
| Panels of the figures | `report/findings_deck/make_charts.py`, `report/cycles_deck/make_charts.py` | PNG panels |
| Figures of this manuscript | `paper/spandb/make_figures.py` | `paper/spandb/figures/` |

The methods and their history, including the withdrawn statements, are documented in `docs/GEOMETRY.md`, `docs/SPANDB_FITS.md`, `docs/SPANDB_CYCLES.md`, `docs/SPANDB_ROBUSTNESS.md` and `docs/SPANDB_EXPLORATION.md`. Unit tests cover the fit tool, the selection rules, the material label and the registration (`tests/`).
