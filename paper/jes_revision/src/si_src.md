# Supporting Information

**Rate Capability and Capacity Fade in Li–SPAN Batteries: Physics-Informed Modeling and Curve Registration**

Carlos Guerrero, Joshua Tran and Perla B. Balbuena

Contents: S1 Literature dataset · S2 Continuum discharge model · S3 Parametric surrogate · S4 Parameter inference · S5 Tests with simulated cells · S6 Reference-curve registration · S7 Statistics · S8 Supplementary results · S9 Record of corrections · S10 Reproducibility · Supplementary figures · References

**Notation.** q, capacity on the mass basis of the source; Q_ref and Q_n, end capacities of the reference and of a later cycle; s, capacity scale; δ, voltage translation; x, fraction of Q_ref at which the shifted reference reaches the end voltage; F_obs, F_scale, F_cut and r_bal, terms of the capacity balance; u, scale factor of the capacity axis relative to the six-electron scheme; U₁–U₃, effective step potentials; b₁₂ and b₃, multipliers of the open-circuit slopes; k₁, rate constant of step 1; Z, series resistance per electrode area; Θ, transport load; V_mid, average of the mean charge and mean discharge voltages; f, factor of the SPAN volume fraction.

## S1. Literature dataset

**Scope.** The database covers experimental articles with SPAN electrodes tested against lithium metal, with any electrolyte. Variants of SPAN (doped, with catalysts, fibers or carbon hosts) are included and labelled. Reviews are registered, but no curve is taken from them, because their curves are copies of other works. Cells with sodium, potassium or magnesium anodes and cells without a lithium anode are registered as out of scope. The corpus consists of the article files collected by the authors; **the search sources, search terms and dates are not recorded in the project files and must be supplied by the authors**. The corpus is therefore not claimed to be complete, and the bibliometric totals of Refs. [@N04;@N05] have a different scope and are not a denominator for it.

**Definitions.** A *publication* is one article with its supporting information. A *material* is one SPAN sample. A *cell* is one electrode combined with one electrolyte; it is not necessarily an independent physical replicate. A *test* is one protocol on one cell (rate test or cycling). A *curve* is one digitized charge or discharge branch. A *series* is the set of discharge curves of one cell and test at one current. A *later cycle* is a curve of a series after its reference cycle.

**Protocol.** The extraction followed a written protocol in five stages: inventory of the files and pairing of each article with its supporting information; classification of each publication from its figure captions; metadata of materials, electrodes, cells and tests; digitization of the curves; and quality control. It was carried out with a large-language-model assistant, and decisions not covered by the protocol were recorded in a decision log and applied to all publications [@O18;@N02]. The rules that matter for the analysis are the following.

1. No value is invented or estimated. A value that is not in the article or its supporting information is recorded as not reported.
2. Every value has a provenance record (file, page, location and, for text, a short quote) and a status: reported, derived with its formula, or assumed.
3. Curves are extracted by code, never transcribed by hand, and each curve carries its extraction method.
4. Ambiguities are recorded as flags and are not decided silently.

**Digitization and quality flags.** The order of preference is numerical data supplied by the authors, vector paths of the figure in the PDF, and the rendered image (600 dpi or more, with curves separated by color). Axes are calibrated with at least two labelled ticks per axis, and each digitized curve is drawn over the original figure. Automated checks compare the end capacity with the value stated in the text (within 5%), the order of the curves with the current, the capacity with the theoretical capacity of sulfur, and the voltage with the stated window. A failed check adds a flag to the curve and does not remove it.

**Visual quality control.** A second researcher visually compared digitized curves with the original plots. This qualitative inspection complemented the automated flags. We did not independently re-digitize a stratified sample to quantify the extraction error [@N24]. Table S{{T:sensitivity}} shows the sensitivity of the main results to the quality flags. A linked, machine-readable release of the tables and their provenance [@N23] is planned (Section S10).

**Table S{{T:corpus}}.** Content of the database and selection of the curves.

{{TABLE:corpus}}

**Reconciliation of the number of publications.** The classification marks 106 + 175 + 17 = 298 records for extraction. One of them (Nano Res., doi 10.1007/s12274-022-5327-x) was confirmed during extraction to be a review without original data, so 297 publications contributed data and 281 of them contributed curves (935 of the 2,933 cells have curves). No DOI appears twice among the records.

**Selection rules.**

- *Temperature.* The temperature of a test is read from the notes of the test or from the temperature field of the cell. A test is used when its stated temperature is between 15 and 35 °C or when no temperature is stated. We call this set nominal ambient or temperature not reported; an unreported temperature is not a measured room temperature. Only 31% of the selected curves have a stated temperature. For the rate fits, the test with the largest number of currents in this set is chosen. Eight fitted cells have only rate tests at −20, 60 or 70 °C and are excluded; three further cells of one publication were refitted with their test at 22 °C instead of −10 °C, which is why an earlier count of 11 affected cells became 8 exclusions.
- *Voltage reference.* Cells whose anode is a lithium–indium alloy [@O28;@O29] are excluded from the rate fits and from every analysis of absolute potentials (V_mid, branch voltages). Analyses of changes inside one cell keep them.
- *Material label.* A SPAN is labelled from the modifier field of the materials table in three classes. *Modifier reported*: selenium or tellurium (matched as element symbols) or another component that stays in the material, such as a metal sulfide, oxide, selenide or telluride, a carbon host, iodine or a coating. *Stated unmodified*: the entry states that there is none. *Not reported*: the field is empty, not reported or not applicable. Table S{{T:labels}} gives the counts.

## S2. Continuum discharge model

The model is that of Simanjuntak et al. [@O08] in one dimension, with the adaptations of Table S{{T:adaptations}}. The cathode occupies 0 ≤ y ≤ L and the separator the region up to the lithium foil, which is a planar boundary with excess lithium. The SPAN species have no transport and obey local balances:

```latex
\frac{\partial c_{S4}}{\partial t} = -\tfrac12 a r_1,\qquad
\frac{\partial c_{S3}}{\partial t} = \tfrac12 a (r_1 - r_2),\qquad
\frac{\partial c_{S2}}{\partial t} = \tfrac12 a (r_2 - r_3),\qquad
\frac{\partial c_{S1}}{\partial t} = \tfrac12 a (r_1 + r_3)
```

Here a is the specific surface of SPAN and r_m the rate of step m per unit surface. The rates follow a Butler–Volmer law with activities of educts and products, and each step has an open-circuit potential that is linear in its reaction coordinate ζ_m:

```latex
r_m = k_{0,m}\left[a^{\mathrm{ed}}_m e^{-x_m} - \delta_m\, a^{\mathrm{prod}}_m e^{x_m}\right],\qquad
x_m = \frac{F}{2RT}\left(\phi_s - \phi_e - U_{0,m} + b_m \zeta_m\right)
```

The factor δ_m is 1 for a reversible step and 0 for an irreversible one (this δ_m is not the voltage translation δ of Section S6). The S²⁻ released by steps 2 and 3 precipitates as Li₂S with a solubility product, and the Li₂S volume reduces the porosity and the active surface:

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

The cell voltage is the potential of the solid phase at the current collector minus the ohmic drop in a series resistance, E = φ_s(0) − Z I, with the lithium foil as the reference.

**Table S{{T:nominal}}.** Nominal parameters (cell of Ref. [@O08], as implemented).

| Parameter | Value |
| --- | --- |
| Cathode thickness; SPAN volume fraction; porosity | 100 µm; 0.0945; 0.87 |
| Separator of the cell of Ref. [@O08] | glass fibre, 618 µm, porosity 0.89 |
| Separator in the geometry-dependent surrogate | polyolefin, 25 µm, porosity 0.41, Bruggeman exponent 2.33 |
| Initial chain concentration; specific surface | 598 mol m⁻³; 10⁷ m⁻¹ |
| Step potentials U₀ | 2.20, 1.90, 1.66 V |
| Open-circuit slopes b | 0.30, 0.28, 0.62 V |
| Effective rate constants k₀ | 2.95, 2.39, 2.34 × 10⁻⁸ mol m⁻² s⁻¹ |
| Transfer coefficient | 0.5 |
| Electrolyte (1 M LiPF₆ in EC:DEC): salt diffusivity; transference number; conductivity | 2.52 × 10⁻¹⁰ m² s⁻¹; 0.1625; 0.796 S m⁻¹ |
| Capacity of the scheme | six electrons per S₄, 1.5 electrons per sulfur atom, 1,254 mAh g_S⁻¹ |
| Sulfur loading of the nominal cell | 0.77 mg_S cm⁻² |

**Table S{{T:adaptations}}.** Choices and adaptations relative to the description of Ref. [@O08]. The finite-volume reference of this work solves the model with these choices and is not an exact replication of the original implementation.

| Item | Choice in this work | Reason |
| --- | --- | --- |
| Faradaic current | includes step 1, which carries one third of the capacity | needed to reproduce the published curves |
| Rate constants | three effective constants fitted to the published curves (misfit 16 and 18 mV at 0.1 and 1 C) | the printed constants put every step at equilibrium, whereas the published dependence on the rate requires the Tafel regime |
| Step 3 | irreversible during discharge | its reverse term contradicts the published evolution of the species |
| Reference concentrations of S²⁻ | from the published break points of the open-circuit curve | not all values are given |
| Step 2 | irreversible in the surrogate | allows the rate constant to be carried by the potential |
| Double layer; start of the discharge | omitted; current ramped over 30 s | smooth initial condition for the surrogate |
| Electrolyte properties | constant | simplification |
| Separator | polyolefin, 25 µm, in the geometry-dependent surrogate | typical of the published coin cells; the cell of Ref. [@O08] has a glass-fibre separator of 618 µm |

**Capacity basis.** The rate in C refers to the capacity of the six-electron scheme. Published currents are used as specific currents on the mass basis of the source and are converted to a current density with the reported loading. The scale factor u is the ratio of the capacity of the cell to the capacity of the scheme per gram; u above 1 does not mean an impossible utilization (Section S4).

**Geometry.** A cell with another cathode is obtained by changing the thickness L and by scaling the SPAN volume fraction with a factor f. The volume fraction of carbon and binder, the chain concentrations and the specific surface scale with f, so the chemistry per chain does not change. The porosity is 0.87 for f = 1 and 0.37 for f = 5.

**Finite-volume solver and its verification.** The equations are discretized with a cell-centred finite-volume method and integrated with a stiff implicit method. The default grid has 20 cathode and 10 separator volumes; it is used for the simulated cells with known parameters, for the solver check of every fit and for the stress tests of Section S5. The 96 reference discharges and the 60 locked test cases of Section S3 use 40 and 20 volumes. (An earlier draft stated 40 and 20 volumes for all uses.) Table S{{T:mesh}} compares both grids with a grid of 80 and 40 volumes in three transport regimes, up to a transport load of 0.024 A m⁻¹. The difference is at most 0.86 mV for the default grid and 0.29 mV for the reference grid, below the error of the surrogate in the same regime (Figure S2). A tighter tolerance of the time integration does not change the result.

**Table S{{T:mesh}}.** Grid convergence of the finite-volume solver (nominal reaction parameters).

{{TABLE:mesh}}

## S3. Parametric surrogate

**Inputs.** The networks take the position y, the time t scaled by the duration of the discharge, and the condition vector of Table S{{T:inputs}}. Each condition is mapped to the interval from −1 to 1 over its range. Time enters with Fourier features and two short-time features.

**Table S{{T:inputs}}.** Parameters of the surrogate and of the fit. The first eight are inputs of the networks; the last three act analytically on the computed voltage.

| Parameter | Role | Range |
| --- | --- | --- |
| Discharge rate | input | 0.08–3 C |
| Potential of step 2 relative to step 1 | input, fitted | −0.15 to +0.28 V around the nominal value |
| Potential of step 3 relative to step 2 | input, fitted | −0.26 to +0.20 V around the nominal value |
| Slope multiplier of steps 1 and 2, b₁₂ | input, fitted | 0.5–1.6 |
| Slope multiplier of step 3, b₃ | input, fitted | 0.4–3.5 |
| Rate constant of step 1 (multiplier), k₁ | input, fitted | 0.1–100 |
| Cathode thickness | input, given | 20–200 µm |
| Factor of the SPAN volume fraction, f | input, given | 1–5 (porosity 0.87–0.37) |
| Common shift of the three potentials | analytic, fitted | ±0.2 V |
| Series resistance per electrode area, Z | analytic, fitted | 0–2,000 Ω cm² |
| Scale factor of the capacity axis, u | analytic, fitted | set by the rate range |

For the irreversible steps 2 and 3 only the product of the rate constant and an exponential of the potential enters the model, so their rate constants are carried by the potentials. A common shift of the three potentials shifts the voltage, and a series resistance subtracts Z I; both are exact properties of the model and need no network input. The three effective step potentials U₁–U₃ reported in the text are combinations of the common shift and the two relative potentials and do not add fitted parameters.

**Structure built into the networks.** Four fully connected networks (four hidden layers, 96 units, tanh) give the reaction extents, the distribution of the reaction rate, the salt concentration and the electrolyte potential.

- *Reaction extents.* Positive outputs P_m define the remaining fractions of the educts e_m = exp(−λ T P_m), from which the extents follow in order, ξ₁ = 1 − e₁, ξ₂ = ξ₁ (1 − e₂), ξ₃ = ξ₂ (1 − e₃). Ordering, bounds and the initial state hold exactly.
- *Charge inventory.* The scale λ is solved at every time so that the charge stored in the extents equals the charge passed.
- *Current.* A positive field distributes the total reaction rate over the cathode and is normalized so that the faradaic current integrates to the applied current.
- *Kinetics.* The local potential difference is the root of the sum of the three Butler–Volmer rates, so the kinetic relations hold exactly.
- *Electrolyte.* The salt concentration is a bounded deviation from its initial value, and the electrolyte potential satisfies the kinetics of the lithium anode by construction.

**Loss.** The loss contains the residuals of the three extent equations, Ohm’s law in the solid and in the electrolyte, the salt balance in cathode and separator with its flux conditions, and the total salt inventory. Groups of residuals are balanced by adaptive weights that equalize their gradient norms; the weights are frozen after 80,000 steps. No voltage curve enters this loss.

**What is supervised.** The duration of a discharge depends on all conditions. It is given by a small network (two hidden layers of 32 units) fitted to the cut-off times of 6,569 finite-volume discharges that cover the range of Table S{{T:inputs}} (maximum error 2.4%, r.m.s. error 0.10%). The field networks are trained up to 95% of this duration, and data beyond the window are not used in a fit. The statement that the primary field networks have no voltage targets therefore does not extend to this time-window network, and the training starts from the weights of the fixed-geometry surrogate.

**Training.** Each step uses 1,536 collocation points in the cathode, 1,024 in the separator and 192 on the boundaries, resampled at every step. The optimizer is Adam with a learning rate that decays from 10⁻³ to 10⁻⁵ over 300,000 steps, in single precision on one CPU core (4.0 to 4.4 days per run). Four runs were made: two from random initialization (seeds 0 and 1) and two started from the weights of the fixed-geometry surrogate (seeds 0 and 1).

**Three sets of reference cases.** (i) *Checkpoint selection*: 24 discharges at low transport load, evaluated during training; the checkpoint with the lowest error on them is kept. (ii) *Validation*: 72 discharges (with set i, 8 sets of reaction parameters, 4 geometries and 3 rates). The run used in this work was chosen as the best of the four runs on these 72 cases, so they are not an untouched test; an earlier draft called them the test set. (iii) *Locked test*: 60 conditions drawn at random inside the trained domain (seed 20261218; rate 0.08–2.8 C, thickness 21–185 µm, transport load up to 0.015 A m⁻¹) after the run had been chosen, solved with the finite-volume solver and evaluated once for all four runs (`a5_locked_test_set.py`). The locked set does not reach the highest transport loads of the validation set (0.024 A m⁻¹).

**Table S{{T:runs}}.** Error of the four training runs against the finite-volume solver.

{{TABLE:runs}}

The error is set by the geometry and the rate. For the run that is used, the median error over the eight sets of reaction parameters at 0.1, 0.5 and 2 C is 0.16, 0.15 and 0.23 mV for a 30 µm cathode with f = 2; 0.16, 0.23 and 2.8 mV for 100 µm with f = 1.5; 0.31, 2.1 and 11 mV for 60 µm with f = 4; and 0.49, 3.9 and 21 mV for 140 µm with f = 3. The accuracy target fixed before training (mean below 2 mV and every case below 5 mV) is not met: on the validation set both parts fail, and on the locked set the mean (1.96 mV) meets the first part but seven of 60 cases exceed 5 mV, all above 0.007 A m⁻¹. At high transport load the error is a nearly constant offset along the discharge, equivalent to a missing series resistance of 2–2.5 Ω cm².

**Transport load.** Θ = I L / ε^1.5 with I in A m⁻² and L in m has units of A m⁻¹. For a uniform reaction and a Bruggeman-type effective conductivity κ ε^1.5, the ohmic drop in the electrolyte of the cathode scales as Θ/κ. Θ does not contain the separator, the concentration polarization, the tortuosity of a real electrode or transport inside the particles, and it is used only to order the cases by transport demand.

## S4. Parameter inference

**Choice of curves.**

1. The rate test with the largest number of currents among the tests at nominal ambient or unreported temperature is used, with one discharge curve per current (the lowest cycle number available). The cycle number of the rate curves is stated for 29 of the 128 eligible cells.
2. The first cycle is never used.
3. Over the common capacity range the mean voltage must fall with the current (tolerance 25 mV). A curve that violates this order is dropped; it is usually the slowest step of a rate test, which still contains the changes of the first cycles.
4. Partial curves, whose points start beyond 15% of the end capacity, are dropped when two complete curves remain.
5. The model is fitted to the slowest and the fastest current that the rate range of the surrogate accepts. All other currents are predicted.
6. Predictions are scored only inside the time window of the surrogate.

**Capacity basis and scale factor.** Capacities and currents are used per mass as published (sulfur, SPAN, or sulfur plus selenium). The scale factor u is the ratio of the capacity of the cell to the capacity of the scheme per gram. It is an operational parameter and not an active fraction: a value above 1 can reflect additional charge storage, a different stoichiometry or the mass basis of the source. The bound u ≤ 1.6 is an operational screen; four calibration-compatible cells fail it.

**Geometry.** The sulfur loading is taken from the publication (95 of the 128 cells). For the other cells a typical loading is assumed and the fit is repeated at half and at twice that loading. The cathode thickness is used when reported (14 cells). Otherwise the factor f is set to 3 (porosity 0.62), the thickness follows from the loading, and the fit is repeated with f = 2 and 4. The spread of these refits is added in quadrature to the uncertainty of each parameter. For 32 cells neither the thickness nor the loading is reported.

**Least squares.** The fit minimizes the voltage residuals at 80 points per curve, uniformly spaced in capacity up to 90% of the end capacity, with equal weight for each curve and bounds on all parameters (Table S{{T:inputs}}). It starts from the centre of the parameter range, from seven points of a Latin hypercube and from a start derived from the data (nine starts). A penalty keeps the data inside the time window of the surrogate.

**Uncertainty.** The standard deviation of each parameter combines the linearized value from the fit, the error floor of the surrogate from the test of Section S5 and the spread of the geometry refits. It does not include the error of the model itself, so a significant difference between two cells is a difference of effective parameters.

**Flags.** Table S{{T:flags}} lists the flags of the 128 eligible fits. The misfit flag is raised above 5 mV, the level at which the misfit exceeds the error of the surrogate; an earlier draft gave 15 mV, which is the level of its second grade.

**Table S{{T:flags}}.** Flags of the 128 eligible fits.

{{TABLE:flags}}

**Applicability criteria.** (i) *Calibration-compatible*: the r.m.s. misfit of the two calibration curves is at most 25 mV. (ii) The finite-volume solver, run at the fitted parameters, agrees with the surrogate within 5 mV. (iii) u ≤ 1.6. (iv) Every prediction at a current between the two calibration currents is within 25 mV. Cells without such a prediction cannot fail criterion iv and are reported as calibration-only. For the cells that meet all criteria the median difference between solver and surrogate is 1.4 mV and the median misfit of the solver against the data is 14 mV. The criteria were written on the first 47 cells and then applied unchanged.

**Table S{{T:rate_funnel}}.** Selection of the rate-tested cells.

{{TABLE:rate_funnel}}

**Table S{{T:thresholds}}.** Sensitivity to the threshold of the voltage misfit (criteria i and iv); see also Figure S4.

{{TABLE:thresholds}}

**Computing time.** Fitting one cell, with nine starts, the geometry refits and the solver check, took a median of 79 s (quartiles 68–92 s) on one CPU core. A matched benchmark of the same inverse problem with the finite-volume solver has not been run, so no speed-up factor is claimed.

**Cycle fits with the continuum model.** For a cycling series, the reaction parameters, the resistance and the cathode thickness are those of the rate fit of the cell. Each cycle has two free parameters, the scale factor and the common potential shift, and the SPAN volume fraction of the model cell is scaled with the scale factor. A cycle is accepted when its misfit is at most 25 mV and its current is inside the rate range. The reference is the first accepted cycle after the first cycle. These fits were run on all cells with a rate fit before the temperature rule was introduced and have not been rerun on the final selection; they are used in the main text only for the comparison between methods of Figure 6.

## S5. Tests with simulated cells

**Rate fits.** Discharges of 20 cells were simulated with the finite-volume solver: four sets of reaction parameters in five cells with a polyolefin separator (100 µm with f = 1; 30 µm, f = 2; 67 µm, f = 3; 75 µm, f = 4; 140 µm, f = 3; loadings from 0.46 to 3.22 mg_S cm⁻²). The true scale factor is 1, the true common shift 0 and the true resistance 20 Ω cm². The curves were converted to specific capacity and specific current and fitted at 0.2 and 2 C exactly as literature cells, with interpolated predictions at 0.5 and 1 C. The data are noise-free.

**Table S{{T:known_truth}}.** Recovery of known parameters in 20 simulated cells.

{{TABLE:known_truth}}

The fixed-geometry surrogate shifts the potential of step 2 by −9 to −15 mV and the rate constant by −17 to −29% in the cells of 67 to 140 µm, and it fails on the thin, light cell (misfit 16 mV, resistance at zero). With the true geometry the mean error of the step-2 potential is within about 1 mV and that of the rate constant within 5% in every cell. The offset of the surrogate at high transport load goes into the resistance (+2.4 to +3.1 Ω cm²) and the common shift (+2.6 mV at 140 µm). This test uses the same forward model for the data and the fit and no noise; it bounds the error of the method and not the error for real cells.

**Cycle fits with the continuum model.** Aged cells were simulated in three geometries (30 µm, f = 2; 67 µm, f = 3; 140 µm, f = 3), with three sets of reaction parameters, at 0.5 and 1 C. A fraction of the SPAN was made inactive at constant porosity (90, 75 and 60% left) while the series resistance grew from 20 to 30, 50 and 80 Ω cm². One further state has a kinetic loss instead (75% left, rate constant of step 1 halved, no resistance growth).

**Table S{{T:cycle_truth}}.** Recovery of the imposed changes by the cycle fit with the continuum model (stored results of the earlier analysis; simulated data, not affected by the selection rules).

| Variant of the fit | Error of the active fraction | Recovered share of the voltage loss | Misfit | State with a kinetic loss |
| --- | --- | --- | --- | --- |
| Model cell scaled with the scale factor (used) | ≤ 0.004 | 0.93–0.99 | ≤ 2.2 mV | misfit 6.5–15 mV |
| Geometry of the rate fit kept | ≤ 0.002 | 0.62–0.67 | ≤ 2.1 mV | misfit 6.7–15 mV |
| Scaled, rate constant also free | ≤ 0.007 | 0.89–0.99 | ≤ 1.6 mV | rate constant recovered (0.47–0.50), misfit 0.1–1.5 mV |
| Scaled, reaction parameters wrong by about one standard deviation | ≤ 0.013 | 0.92–1.04 | ≤ 3.9 mV | misfit 8–17 mV |

**Stress tests of the registration.** The registration of Section S6 was applied to simulated curves in which one property was changed relative to a reference discharge (`a4_fv_tests.py`; Table S{{T:stress}} and Figure S5). The tests separate three kinds of evidence. *Algebraic checks*: a scaled capacity axis and a uniform shift are recovered exactly, and the balance closes. *Changes represented in the model*: an inactive fraction is recovered within 0.001, with a translation of 5–25 mV although the resistance did not change; a larger series resistance gives s = 1 and δ = I ΔZ; a slower or faster step 1, shifted step potentials and a steeper slope of step 3 give apparent scales between 0.96 and 1.21 and misfits up to 26 mV; halved electrolyte transport properties give s = 1. *Changes not represented in the model*: a finite lithium inventory is not simulated. A discharge that simply stops at 80% or 60% of the capacity with an unchanged profile, as a labelled stand-in for a capacity-limited cell, gives s = 1; the loss appears in the cut-off term when the curve just ends and in the remainder when it ends with a sharp drop to the cut-off voltage. A raised cut-off voltage gives s = 1 and a cut-off term of 0.06–0.30. Voltage noise of 2, 5 and 10 mV on both curves leaves s unbiased, whereas an error of the capacity axis of the later curve propagates to s one to one.

**Table S{{T:stress}}.** Registration of simulated curves with one imposed change.

{{TABLE:stress}}

The earlier analysis of 54 simulated aged states (three geometries, three sets of reaction parameters, two currents, three levels of ageing) gave the same result: s within 0.010 of the imposed fraction, and a registered translation of 1.05 to 2.7 times the part caused by the resistance (median 1.26), because it also contains the kinetic cost of the same current on less accessible material.

## S6. Reference-curve registration

**Procedure.** A discharge curve V_n(q) is compared with a reference curve of the same cell, test and current. Both curves are sorted by capacity and interpolated linearly. The later curve is sampled at 80 points between 5% and 90% of its own end capacity (from its first point when the curve starts later). For a trial capacity scale s, the reference is evaluated at q/s; points that fall outside the capacity range of the reference are not used, and no curve is extrapolated. The translation δ is the mean difference over the points used, which is the least-squares solution for a constant, and the cost is the r.m.s. difference after removing δ. At least 70% of the points must be inside the reference. The scale is found on a logarithmic grid of 241 values from 0.25 to 1.8 and refined by a golden-section search. A cycle is rejected when its misfit exceeds 25 mV or when s lies within 2% of a bound. Cycles whose end capacity is below 67% of that of a later cycle of the same series are treated as outliers and removed before the reference is chosen.

**Reference cycle.** The reference is the first available cycle from cycle 10 on. The series is the set of curves of one cell and test at one current; when the current is not recorded, the curves of one test are taken as one series (324 of the 551 series with two or more cycles have a recorded current).

**Capacity balance.** x is the capacity of the first reference point whose voltage is at or below the end voltage of the later curve plus δ, divided by Q_ref; there is no interpolation between points, and x = 1 when the shifted reference never reaches that voltage. The terms are F_obs = 1 − Q_n/Q_ref, F_scale = 1 − s, F_cut = s (1 − x) and r_bal = F_obs − F_scale − F_cut. Shares are quoted only for series with F_obs ≥ 0.10 and are not clipped. Because s can exceed 1 and δ can be negative, the share of the scale term can exceed 1 or be negative.

**Table S{{T:reg_funnel}}.** Selection of the cycling series.

{{TABLE:reg_funnel}}

**Table S{{T:balance}}.** Terms of the capacity balance at the last accepted cycle of each series.

{{TABLE:balance}}

**Practical identifiability.** For V(q) = V_ref(q/s) − δ and a = ln s, the sensitivities are ∂V/∂a = −(q/s) V′_ref(q/s) and ∂V/∂δ = −1. A flat reference makes the first sensitivity small, and a reference with a constant value of q V′_ref makes the two columns proportional. We evaluated each accepted later cycle on a fixed support, the points that stay inside the reference for every s within ±15% of the estimate (at least 30 points; 555 of 575 cycles) (`a2_registration.py`; Table S{{T:identifiability}} and Figure S6). We report (i) the r.m.s. voltage change produced by a 5% change of s after δ is re-optimized; (ii) the condition number of the two-column sensitivity matrix with the columns scaled to a 5% change of s and a 20 mV change of δ; (iii) the interval of s within which the misfit m(s) stays below (m_min² + σ²)^½ for a voltage noise σ of 3, 5 or 10 mV; and (iv) a blocked cross-validation in which each of four capacity intervals is predicted from the other three with the two-parameter form, with a translation only (s = 1) and with a scaling only (δ = 0). The 80 interpolated points are not independent measurements, so these intervals are profile widths and not confidence intervals.

**Table S{{T:identifiability}}.** Practical identifiability of the capacity scale for the accepted later cycles.

{{TABLE:identifiability}}

**Sensitivity to the settings.** Table S{{T:sensitivity}} repeats the selection and the three main results with other overlap rules, fitting windows, a fixed support, other reference cycles, tests with a stated ambient temperature only and curves without a quality flag (Figure S7). All rows were computed in this revision with the final selection and label rules. With the window 5–95% the share is lower (0.93) because the steep end of the discharge enters the fit.

**Table S{{T:sensitivity}}.** Sensitivity of the main results to the settings of the registration and to the selection of the data.

{{TABLE:sensitivity}}

**Mean voltages, V_mid and gap.** The mean voltage of a branch is taken between 10% and 80% of its own end capacity, so each branch is averaged over its own delivered capacity; a common capacity range for both branches has not been tested. For a cycle with both branches, V_mid is the average of the mean charge and mean discharge voltages and the gap is their difference. For the relation with the sulfur content, each cell contributes one value, at its slowest current and at a cycle between 5 and 50. In the analysis of the branches during cycling, a change counts when the mean discharge voltage differs by at least 20 mV from the reference cycle.

**Charge-branch slope and zero-current gap.** The slope of the mean charge voltage against the current density over the currents of a rate test, by least squares for three or more currents and by difference for two, is the charge-branch slope in Ω cm². The gap at zero current is the intercept of a linear fit of the gap against the current density; it is available for the cells with a reported loading. Each cell contributes one rate test. The stored table has one row per rate test, and two cells appear twice; the earlier draft quoted its rows as cells (98 and 56 instead of 96 and 55).

## S7. Statistics

Cells of one publication share the laboratory, the materials and the purpose of the study, so the publication is the unit of inference. A cell, a series and a later cycle are nested in a publication.

- *Continuous outcomes* (effective parameters, V_mid): linear mixed models with a random intercept per publication, fitted by restricted maximum likelihood. A random intercept does not isolate the relation inside publications; for the sulfur content the predictor was therefore split into the mean of each publication and the deviation from it.
- *Binary outcome* (all criteria met or not): logistic regression with generalized estimating equations, an independence working correlation, robust standard errors and the publication as the cluster. Proportions are given with Wilson intervals.
- *Rates per 100 cycles* are skewed and are converted to normal scores before a mixed model with a random intercept per publication. This is the primary test of every group contrast. Secondary tests are a two-sided Mann–Whitney test on the median of each publication and a permutation test in which the group labels are exchanged between publications (4,000 or 10,000 permutations; publications with series in both groups keep their labels and the labels of the other publications are permuted). A Mann–Whitney test by series is listed for completeness and is not used for inference.
- *Intervals of medians and of differences of medians* come from resampling publications with replacement (4,000 resamples, fixed seed).
- *Common horizon.* The loss of s at 50, 100 or 200 cycles after the reference is interpolated linearly between the accepted cycles of a series and is not extrapolated beyond its last cycle.
- *Pairs inside a publication* are compared at the last common cycle. The two series must have the same reference cycle, separator, anode, stated temperature and cell format, and their currents may differ by at most 0.11 in absolute log ratio when both are reported; pairs in which both currents are missing are eligible, pairs with one missing current are not. For a modified SPAN and its control the orientation is fixed (modified minus control), several pairs of one publication are summarized by their median, and the sign test is made over publications. A control is either stated to be unmodified or has no statement about modification, and the comparison is repeated with stated controls only. Pairs in which the better cell is chosen by the outcome are descriptive only.
- *Screen.* Sixteen predictors (14 properties of the cells and two descriptors of the test) were tested against three outcomes. The 48 p-values form one family and are reported with Benjamini–Hochberg q-values [@O19] in Table S{{T:screen}}.
- *Missing data.* Each analysis uses the cells or series for which its variables are reported; the denominators are given with every result. A property that is not reported is coded as missing and never as zero or as absent. The broad modifier contrast pools materials stated to be unmodified and materials without a statement. Contrasts between electrolyte classes leave out the three series without a reported electrolyte; Table S{{T:contrasts}} also gives the result with these series in the non-carbonate group.
- *Fit flags.* Model-based results (Figures 4 and 5b) are repeated without fits flagged as poorly identified or with a parameter at a bound, and without any flag (Table S{{T:flag_sensitivity}}).

The analysis was exploratory: the hypotheses about electrolytes and materials were not fixed in advance. Publication-level inference accounts for the dependence inside publications, and not for publication bias or for confounding between studies.

## S8. Supplementary results

### Rate tests

**Table S{{T:classes_fit}}.** Eligible cells and cells that meet all applicability criteria by electrolyte class.

{{TABLE:classes_fit}}

**Table S{{T:loading}}.** Applicability by sulfur loading (95 eligible cells with a reported loading). The earlier draft used rank quartiles of 24, 23, 24 and 24 cells, which split cells with the same loading of 1.00 mg_S cm⁻² between two groups; the groups below are defined by the loading values.

{{TABLE:loading}}

**Registration of rate tests.** In the rate tests of 115 cells from 62 publications (464 curves), each curve was registered on the slowest curve of the same test (stored result of `explore_spandb.py`, final selection rules). At five times the slowest current the capacity is 0.86 of its slow value (quartiles 0.71–0.91) and the capacity scale is 0.92 (0.76–0.98); the scale is below 0.90 in 44% of the cells and below 0.80 in 29%. In 32 simulated cells of the continuum model, with the same current ratio and the same registration code, the scale is between 0.92 and 1.01. The misfit of the calibration fit increases as the capacity at five times the slowest current decreases (rank correlation −0.39, p < 0.001; 94 cells). This scale describes the dependence on the current inside one test and depends on the history of the test [@N25]; it is not a degradation.

**Effective parameters of the cells that meet all criteria.** The medians of the three effective step potentials are 2.21, 1.97 and 1.57 V, and the median Z is 48 Ω cm² (41 cells with a reported loading). The median scale factor is 1.28 for the 43 cells with capacities per mass of sulfur.

**Table S{{T:u_class}}.** Effective parameters of the 54 cells that meet all criteria by electrolyte class: value for carbonate and difference of the other classes (mixed model with a random intercept per publication; 95% interval and p-value). The last two columns are the standard deviations between publications and between cells of one publication. Stored results of the analysis with the final selection rules.

| Parameter | Carbonate | Dilute ether | LHCE | Other liquid | Between | Within |
| --- | --- | --- | --- | --- | --- | --- |
| U₁ (mV) | 2,182 | +47 (14 to 80; 0.005) | +25 (−26 to 76; 0.34) | +10 (−63 to 82; 0.80) | 1 | 61 |
| U₂ (mV) | 1,978 | +12 (−34 to 58; 0.61) | −3 (−68 to 61; 0.92) | −2 (−85 to 81; 0.96) | 16 | 67 |
| U₃ (mV) | 1,636 | −23 (−111 to 66; 0.61) | −96 (−213 to 21; 0.11) | −124 (−277 to 29; 0.11) | 97 | 90 |
| Z (Ω cm²), 41 cells | 47 | +46 (−15 to 108; 0.14) | +67 (−6 to 140; 0.07) | too few cells | 64 | 44 |

**Table S{{T:flag_sensitivity}}.** Model-based results with and without flagged fits.

{{TABLE:flag_sensitivity}}

**Table S{{T:z_charge}}.** Fitted effective resistance Z against the charge-branch slope of the same rate test, one row per cell.

{{TABLE:z_charge}}

For the 16 fitted cells from 10 publications with a reported impedance and electrode area, the rank correlation between the reported impedance and Z is 0.26 (p = 0.33), with medians of 88 and 62 Ω cm². The reported values come from different states of charge and protocols.

**Table S{{T:z_pairs}}.** All pairs of cells that meet the applicability criteria, share the cathode in one publication and differ in the electrolyte or in an additive. The pairs were selected by this rule alone, before the differences were examined. Electrolytes are abbreviated from the database records.

{{TABLE:z_pairs}}

In the pairs of Li 2017 and Liu 2024 the loading is not reported, so Z refers to the area of the model cell and the size of the difference is not comparable with the other pairs. In the pairs of Li 2017 the common shift is at a bound, and in the pair of Chen 2020 the rate constant is at a bound and the fit is not unique. The figure of an earlier draft showed six of these pairs with the sign of each chosen so that the difference was negative; Figure 4b shows all 16 with one orientation.

### Apparent potentials

**Table S{{T:sulfur}}.** V_mid against the sulfur content of the SPAN (one value per cell).

{{TABLE:sulfur}}

The mixed-model slope is sensitive to a few cells: it is 2.6 mV per wt % when the 13 cells with V_mid below 1.9 V are left out, and two cells with a high sulfur content and a low V_mid dominate the subset with a recorded current. A robust line through the publication medians keeps a positive slope in both halves of the data. In one cell the gap is negative, which suggests exchanged branch labels, and one cell has V_mid of 1.13 V, which suggests an unrecorded voltage reference; neither changes the conclusions. The slopes of the single publications are shown in Figure S9.

### Cycling

**Table S{{T:labels}}.** Label of the SPAN material in the database and in the 263 series that span at least 20 cycles.

{{TABLE:labels}}

**Table S{{T:contrasts}}.** Group contrasts of the capacity-scale loss, with the denominators and all tests.

{{TABLE:contrasts}}

**Table S{{T:by_span}}.** Capacity-scale loss per 100 cycles by length of the test.

{{TABLE:by_span}}

**Table S{{T:classes_fade}}.** Cycling by electrolyte class (263 series that span at least 20 cycles; medians).

{{TABLE:classes_fade}}

**Table S{{T:pairs_modified}}.** Pairs of a modified SPAN and a control cycled in the same electrolyte in the same publication. The control is stated to be unmodified or has no statement about modification.

{{TABLE:pairs_modified}}

The modifiers of the 11 publications are selenium or tellurium (3) and reduced graphene oxide, black phosphorus, TiO₂, iodine, MoS₂, a polydopamine coating, boric acid and FeS₂ (8), as recorded in the database. The four controls without a statement are the base materials of their publications, named SPAN or S/DPAN in the database; their label follows the rule of Section S1 and was not changed after the results were seen. In the pair of Wang 2024 at 200 mA g⁻¹, the digitized cycle-200 discharge of the selenium-modified cell ends at 184 mAh g⁻¹, whereas the text of that article states 322 mAh g⁻¹ after 200 cycles; the curve carries a quality flag and should be checked against the source figure. The median of that publication is positive with or without this pair. For pairs in which the cell with the higher capacity is called the better one, the median difference of capacity at the last common cycle is 23 points for two electrolytes on the same cathode (24 pairs, 13 publications), 21 points for an additive (10 pairs, 8 publications) and 7 points for two SPAN materials in the same electrolyte (30 pairs, 21 publications). A positive difference is built into that selection, so these numbers are descriptive.

**Capacity retention stated in the text.** For the retention stated in the text of 63 publications (158 cells), a mixed model with the length of the test gives no detected effect of a modifier (p = 0.19) nor of the carbonate class (p = 0.64). This is a stored result with the two-class label of the earlier analysis; the outcome and the selection differ from those of the registration.

**Model-selected subset.** In the 42 series with a trend that the cycle fits of the continuum model could analyze (40 cells, 28 publications), carbonate cells lost 1.0% and the others 5.4% of the scale factor per 100 cycles (p = 0.007 by series, p = 0.049 for publication medians, p = 0.035 for the permutation). The contrast is absent in the 263 series analyzed by registration (Table S{{T:contrasts}}).

**Table S{{T:screen}}.** Screen of 16 predictors against the rates per 100 cycles: all 48 tests.

{{TABLE:screen}}

### Early cycles

**Table S{{T:first_cycle}}.** First discharge.

{{TABLE:first_cycle}}

In series referenced at cycle 2 or 3 (106 series, 64 publications), by cycles 4–15 the capacity is 0.96 of the reference (quartiles 0.93–0.98), s is 1.07 (1.00–1.10), δ is −27 mV (−49 to −5) and the remainder of the balance is −0.10 (−0.13 to −0.05). With both branches (80 series, 48 publications), the mean discharge voltage rises by 78 mV between cycle 2 and cycles 4–15 and the mean charge voltage rises by 54 mV.

## S9. Record of corrections

**Corrections made before the earlier draft.** Three errors of selection or classification had been found and corrected. (1) The choice of the rate test did not consider its temperature; 11 of 141 fitted cells had used a test at −20, −10, 60 or 70 °C. (2) Five fitted cells have a lithium–indium anode and had been counted as cells that the model does not describe. (3) The first rule that labelled a SPAN as modified treated every entry other than an exact “none” as a modifier and matched the symbols of selenium and tellurium inside unrelated words. A fourth point is a matter of selection and not an error: a contrast between electrolyte classes found in the series that the continuum model could analyze did not hold in the full set (Section S8).

**Changes of this revision.** Table S{{T:changes}} lists the statements that changed after the consistency audit, and Table S{{T:changes2}} those of the second revision. Results that were not recomputed are marked as stored results where they appear.

**Table S{{T:changes}}.** Statements of the earlier draft and of this revision.

| Item | Earlier draft | This revision |
| --- | --- | --- |
| Publications with data | 297, with 298 in the classification table | 297; one of the 298 records is a review without original data |
| Temperature selection | “room temperature” | nominal ambient or temperature not reported; 31% of the selected curves have a stated temperature |
| Reference cases of the surrogate | 24 selection and 72 test cases | 24 selection, 72 validation (used to choose the run) and 60 locked test cases; locked mean 2.0 mV, maximum 17.7 mV |
| Grid of the finite-volume solver | 40 and 20 volumes | 20 and 10 by default, 40 and 20 for the reference cases; convergence in Table S{{T:mesh}} |
| Cells that meet all criteria | 54 “described” cells | 54 = 33 interpolation-tested + 21 calibration-only |
| Loading groups | 15/24, 11/23, 11/24, 3/24 (rank quartiles) | 15/24, 18/33, 4/14, 3/24 (groups by value) |
| Odds ratio per e-fold of loading | 0.34 (0.17–0.69), 93 cells | 0.32 (0.16–0.64), 95 cells; the two cells without an electrolyte class had been dropped |
| Misfit flag | above 15 mV | above 5 mV (all 128 cells) |
| Z against the charge branch | 56, 46 and 28 cells; 0.57, 0.70, 0.79 | 55, 45 and 27 cells; 0.58, 0.71, 0.79 (one cell was counted twice) |
| Pairs of formulations in Figure 4b | six pairs, each drawn with a negative sign | all 16 pairs, cell B minus cell A |
| Gap at the slowest current; zero-current intercept | 0.36 V, 98 cells; 0.32 V, 58 cells | 0.37 V, 96 cells; 0.32 V, 57 cells |
| Sulfur content inside publications | +3.0 ± 1.4 mV per wt %, p = 0.04; 13 of 26 positive | within-publication slope +3.0 (−0.6 to 6.6), p = 0.10; 12 of 24 with a range of at least 1 wt % positive |
| Series for registration in Figure 1 | 444 candidate series | 551 series with two or more cycles, 332 with a reference at cycle 10 or later, 273 accepted (the number 444 is not reproduced) |
| Label of the materials | 618 unmodified, 70 Se or Te, 143 other | 511 not reported, 107 stated unmodified, 70 Se or Te, 143 other |
| Test of the modifier contrast | p = 0.001 in the figure, “publications as the unit” | p = 0.0015 from the mixed model (the figure had truncated it); p = 0.0055 for publication medians; p = 0.016 for the permutation |
| Pairs of modified and unmodified SPAN | 7.6 points in the text, 7.4 in the table | 7.6 points of s and 7.4 points of capacity, both medians over publications |
| Axis of Figure 8 | values beyond −30 and 60 drawn at the edge (19 series) | all values shown |
| First cycle | 319 cells, 153 publications; 1,818 mAh g_S⁻¹, 73% above 1,675; +269 and +33 mV | 315 cells, 152 publications; 1,795 mAh g_S⁻¹, 65% above 1,675 for curves reported per mass of sulfur; +263 and +31 mV for the 121 cells with both branches |
| Terminology | active material left or lost; model-free; described | capacity scale and its contraction; without a continuum model; applicability criteria |

**Table S{{T:changes2}}.** Changes of the second revision.

| Item | Before | Second revision |
| --- | --- | --- |
| Electrolyte classes | the three series without a reported electrolyte were counted in the non-carbonate group (5.2% vs 6.9%, p = 0.31) | contrasts between known classes (5.2% vs 6.7%, 135 vs 125 series, p = 0.38); the earlier grouping is kept as a sensitivity row; the conclusion is unchanged |
| Modified SPAN and its control | “unmodified” control in 14 pairs | 10 controls stated to be unmodified and 4 without a statement; with stated controls only, 7 of 7 publications positive, median 8.9 points, p = 0.016 |
| Figure 8b | axis “s(modified) − s(unmodified)” | “s(modified) − s(control)”; controls without a statement drawn open |
| Table S{{T:pairs_modified}} | two rows of Wang 2024 without their current | current, mass basis and reference cycle of every pair |
| Series of the registration | grouped by cell, test and current, labelled by test and current | the mass basis is part of the key and of a stable identifier; no series changed (no two bases share a cell, test and current) |
| Stress tests (Table S{{T:stress}}) | stored current density and ohmic drop 1000 times too small in the result file; transport load of the grid cases computed with a wrong porosity | corrected in `a4_fv_tests.py`; Table S{{T:mesh}} now gives the transport load of each grid case; the simulated curves and all other values are unchanged |
| Model-based results | without a sensitivity to the fit flags | repeated without flagged fits (Table S{{T:flag_sensitivity}}); the effect of dilute ether on U₁ falls from 47 to 30 mV, and to 21 mV (not detected) when every flagged fit is left out |
| Lithium anode in Li–SPAN cells | “losses at the lithium anode can dominate while the cathode retains its sulfur” | “significant losses at the lithium anode while the cathode morphology is largely retained” [@O17] |
| Locked test of the surrogate | mean 2.0 mV | mean 1.96 mV; the target for the mean is met, the target for every case is not |
| References | authors abbreviated, several volumes missing | author lists and volumes completed from the authors' bibliographic check; S references one per paragraph |

## S10. Reproducibility

The project repository contains the analysis scripts and the frozen results of this revision under `paper/jes_revision/results/`. The file `results_manifest.json` links each headline number to its result file and key and checks that it appears in the built manuscript. The rate fits, the registration and the example profiles of Figures 3a and 6a also need the database snapshot, and repeating the surrogate calculations needs the trained checkpoints; neither is in the repository. `paper/jes_revision/check_inputs.py` lists these inputs with their SHA-256 checksums and reports which are present. Table S{{T:scripts}} lists the scripts and their outputs.

**Table S{{T:scripts}}.** Scripts and outputs.

| Step | Script | Output |
| --- | --- | --- |
| Design of simulations and time window | `scripts/lispan_geo_design.py` | `configs/lispan_geo_design_v5.json` |
| Training of the surrogate | `scripts/lispan_geo_train.py` with `configs/lispan_geo_v5.json` | `results/lispan_geo_runs/geo_v5_warm_s0/best.pt` |
| Test with known parameters | `scripts/lispan_geo_known_truth.py` | `results/lispan/geometry/known_truth_v5_0.2+2.json` |
| Rate fits of the database | `scripts/lispan_spandb_fit.py` | `results/lispan/spandb_v5_rt/` |
| Statistics of the rate fits | `report/spandb/analyze_spandb.py` | `report/spandb/analysis_v5_rt.json` and `.csv` |
| Cycle fits with the continuum model | `scripts/lispan_spandb_cycles.py`, `scripts/lispan_cycle_known_truth.py`, `report/cycles/analyze_cycles.py` | `results/lispan/cycles/`, `report/cycles/cycles_v5_all.json` |
| Registration, charge curves, V_mid, first cycle, screen | `report/explore/explore_spandb.py` | `report/explore/explore_spandb.json`, `report/explore/tables/` |
| Model-selected subset, text retention | `report/explore/robustness_cycles.py` | `report/explore/robustness_cycles.json` |
| Corpus counts, rate-fit funnel, thresholds, loading | `paper/jes_revision/analysis/a1_corpus_ratefits.py` | `results/a1_corpus_ratefits.json`, `a1_rate_cells.csv` |
| Registration funnel, balance, identifiability, sensitivity | `paper/jes_revision/analysis/a2_registration.py` | `results/a2_registration.json`, `a2_*.csv` |
| Labels, contrasts, horizon, pairs, sulfur content, first cycle, screen | `paper/jes_revision/analysis/a3_statistics.py` | `results/a3_statistics.json`, `a3_*.csv` |
| Grid convergence and stress tests | `paper/jes_revision/analysis/a4_fv_tests.py` | `results/a4_fv_tests.json`, `a4_stress_rows.csv` |
| Locked test set of the surrogate | `paper/jes_revision/analysis/a5_locked_test_set.py` | `results/a5_locked_test_set.json` |
| One row per cell; first-cycle denominators | `paper/jes_revision/analysis/a6_unique_cell_checks.py` | `results/a6_unique_cell_checks.json` |
| Model-based results with and without flagged fits | `paper/jes_revision/analysis/a7_flag_sensitivity.py` | `results/a7_flag_sensitivity.json` |
| Inputs, checksums and versions | `paper/jes_revision/check_inputs.py` | `inputs_sha256.json` |
| Figures | `paper/jes_revision/make_figures.py`, `make_si_figures.py` | `paper/jes_revision/figures/` (PDF and PNG) |
| Tables of this document, numbering of references | `paper/jes_revision/make_si_tables.py`, `build.py` | `src/si_tables/`, `manuscript.md`, `supporting_information.md`, `reference_crosswalk.md` |

**Environment and seeds.** Python 3 with numpy, scipy, pandas, statsmodels 0.15 and PyTorch (CPU, single precision for the surrogate). Seeds: training runs 0 and 1; locked test set 20261218; resampling and permutation seed 0. A rerun of `report/explore/explore_spandb.py` in a fresh environment reproduced the stored results to eight digits; the second revision then changed only the class contrasts and added identifiers to the pair table (Table S{{T:changes2}}). A package lock file, a public archive with a persistent identifier and a license for code and data do not exist yet.

**Data release.** The derived tables contain cell, material and publication identifiers, the DOI, the source figure of every curve, the mass basis, the current, the stated temperature and the quality flags. The release of the digitized curves is subject to the rights of the original publications and is pending approval; the original article files are not redistributed.

## Supplementary figures

![Figure S1](figures/figS1_training_runs.png)

**Figure S1.** Four training runs of the surrogate. (a) Mean r.m.s. error against the finite-volume solver during training on the 72 validation cases (upper curves) and on the 24 checkpoint-selection cases (dotted). (b) Error on the 60 locked test cases against the transport load; dashed lines mark 2 and 5 mV. (c) Cumulative distribution of the error on the locked test set. The warm-start run with seed 0 is the surrogate used in this work.

![Figure S2](figures/figS2_mesh_convergence.png)

**Figure S2.** Grid convergence of the finite-volume solver: r.m.s. voltage difference from a grid of 80 cathode and 40 separator volumes in three transport regimes, for the default grid, the grid of the reference cases and the default grid with a tighter tolerance of the time integration. The dashed line marks 1 mV.

![Figure S3](figures/figS3_example_fits.png)

**Figure S3.** Examples of rate fits. (a–c) Cells that meet all applicability criteria; the cell in (b) has no intermediate current and is calibration-only. (d) Calibration-compatible cell whose interpolated currents are not reproduced. (e) Cell with a calibration misfit above 25 mV. (f) Cell at high transport load in which the surrogate differs from the solver. Dots are digitized data, solid lines the fit at two currents, dashed lines interpolated and dotted lines extrapolated predictions. Sources: (a) doi 10.1021/acsnano.9b10083; (b) Ref. [@O25]; (c) Ref. [@O22]; (d) doi 10.1016/j.jpowsour.2018.11.094; (e) doi 10.1016/j.cej.2023.144142; (f) doi 10.1002/adfm.201902929.

![Figure S4](figures/figS4_threshold_sensitivity.png)

**Figure S4.** Number of calibration-compatible cells and of cells that meet all applicability criteria for four thresholds of the voltage misfit, for all eligible cells and for the cells with a transport load up to 0.006 A m⁻¹. The hatched part is calibration-only.

![Figure S5](figures/figS5_registration_stress_tests.png)

**Figure S5.** Stress tests of the registration on simulated curves: difference between s and the imposed scale, voltage translation δ and misfit for each imposed change (eight cases per row: two cathodes, two sets of reaction parameters, two currents). The axes of δ and of the misfit are linear near zero and logarithmic beyond. *Aged case: inactive fraction 0.25 and series resistance 50 Ω cm².

![Figure S6](figures/figS6_identifiability.png)

**Figure S6.** Practical identifiability of the capacity scale for the accepted later cycles evaluated on a fixed support. (a) R.m.s. voltage change for a 5% change of s with δ re-optimized; the dashed line marks 5 mV. (b) Full width of the interval of s for three noise levels; the dashed line marks a half-width of 0.05. (c) Misfit on held-out capacity intervals in a blocked cross-validation for the two-parameter form and for the two one-parameter forms.

![Figure S7](figures/figS7_registration_sensitivity.png)

**Figure S7.** Sensitivity to the settings of the registration and to the selection of the data. (a) Share of the observed loss assigned to the capacity scale in series with at least 10% fade (median and quartiles). (b) Median capacity-scale loss of modified SPAN and of the other series. (c) Median capacity-scale loss of carbonate cells and of the other classes. p-values are Mann–Whitney tests on publication medians.

![Figure S8](figures/figS8_horizon_and_length.png)

**Figure S8.** Dependence of the modifier contrast on the horizon and on the length of the test. (a) Loss of the capacity scale at 50, 100 and 200 cycles after the reference, interpolated inside each series; bars are medians and p-values are for publication medians. The axis is linear within ±10 and logarithmic beyond. (b) Median capacity-scale loss per 100 cycles by length of the test.

![Figure S9](figures/figS9_sulfur_content_within_publications.png)

**Figure S9.** Slope of V_mid against the sulfur content inside single publications with a range of at least 1 wt % (number of cells and range in parentheses; larger symbols for more cells). The line and the band are the within-publication slope of the mixed model and its 95% interval. Triangles mark three slopes beyond the axis.

![Figure S10](figures/figS10_first_cycle.png)

**Figure S10.** First discharge. (a) Ratio of the first discharge capacity to the capacity of a cycle between 2 and 5 of the same test. (b) First discharge capacity per mass of sulfur for all cells with a sulfur basis; the dashed line is the capacity of the reduction of sulfur to Li₂S.

## References

{{REFERENCES}}
