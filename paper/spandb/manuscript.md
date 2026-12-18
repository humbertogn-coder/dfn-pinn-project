<!-- Copy of the working document https://claude.ai/artifact/KNPRHm4YRhxJq388PGPsEt (tab "Manuscript"), exported 2026-11-28. The working document is the version to edit; regenerate this copy after changes. -->

# Mining the published voltage curves of Li–SPAN batteries with a physics-informed neural network and model-free curve registration

Draft of 2026-11-28 (exported from the working document)

Carlos Guerrero, Joshua Tran and Perla B. Balbuena. Department of Chemical Engineering, Texas A&M University, College Station, Texas, United States.

*Test manuscript, draft 1. Working title, author list and journal are placeholders. Every number comes from the derived tables of the project repository. References marked \[verify\] were written from memory and must be checked against the source.*

## Abstract

Sulfurized polyacrylonitrile (SPAN) cathodes have been reported in hundreds of publications. Each one shows voltage–capacity curves, but these curves are rarely compared across studies. We assembled a database of 8,001 digitized curves from 2,933 Li–SPAN cells in 297 publications and analyzed it with two complementary tools. The first is a physics-informed neural network (PINN) that reproduces a continuum model of the Li–SPAN cell for any discharge rate between 0.08 and 3 C, any chemistry within a parameter range, and the thickness and porosity of each cathode. With it, a rate test is fitted in one to two minutes. Including the cathode geometry reduces the error of the recovered reaction potentials from 13–52 mV to 1.5–4.6 mV in simulated cells. The second tool is a model-free curve registration that separates the loss of accessible active material from additional voltage loss during cycling.

At room temperature the continuum model describes 54 of 128 cells, and the fraction falls from 62% to 12% between the lowest and the highest quartile of sulfur loading. When the same cathode is tested with two electrolytes, the main change is the fitted cell resistance (20–164 Ω cm² in six pairs). Charge curves that the fits never used confirm the direction of the change in 9 of 10 pairs. Across 113 publications the midpoint potential rises by 3.9 mV per wt % of sulfur in SPAN. In 125 cycling series from 74 publications, a median of 97% of the lost capacity is active material that becomes inaccessible. SPAN with a dopant or another additive in the material loses active material about three times more slowly than unmodified SPAN (2.5% against 7.9% per 100 cycles), whereas no electrolyte class shows an advantage across publications. We also report the limits of the approach, including two data-selection errors and one conclusion that did not hold in the full database.

## 1. Introduction

Sulfurized polyacrylonitrile (SPAN) stores sulfur covalently bound to a carbonized polymer backbone \[1–4\]. Unlike elemental sulfur cathodes, SPAN cycles in carbonate electrolytes without dissolved polysulfides, and it has been studied with ether, concentrated and solid electrolytes, with dopants such as selenium and tellurium, and with many additives. The result is a large and heterogeneous literature. Studies are usually compared through a few numbers, such as the capacity at a given rate or the retention after a number of cycles. These numbers depend on the sulfur loading, the current, the cell build and the test protocol, so they are difficult to compare between laboratories.

The voltage–capacity curves published in the same studies contain more information. The position of a curve reflects the reaction potentials, its dependence on the current reflects resistance and kinetics, and its change during cycling shows whether a cell loses accessible material or loses voltage. Extracting this information from many publications requires three things: the curves in numerical form with their metadata, a model that is fast enough to be fitted to hundreds of cells, and measures that remain valid when the model does not apply.

Simanjuntak et al. \[5\] formulated a continuum model of the Li–SPAN cell with three sequential reduction steps of the bound sulfur chain, Li₂S precipitation and electrolyte transport, and validated it against the discharge of one cell at several rates. Fitting such a model with a conventional solver takes tens of minutes per cell from a good starting point and hours with multiple starts. In addition, published cells differ from the validated cell in cathode thickness, porosity and separator, and these differences can be mistaken for differences in chemistry. Physics-informed neural networks (PINNs) \[6,7\] offer a way to remove this cost. A PINN that takes the model parameters as inputs is trained once and then returns a discharge curve in milliseconds for any condition in its range.

A model fit has two limitations for a literature study. First, it only covers cells that the model can describe. Second, most published cycling data come from cells without a rate test, so the chemistry of the cell cannot be calibrated. Voltage-curve analysis without a model is well established for lithium-ion cells, where shifts and compressions of the curve are assigned to degradation modes \[8,9\]. A similar idea can be applied to Li–SPAN cycling curves. Finally, cells from one publication share a laboratory, a material and a purpose, so they are not independent observations. A literature analysis must treat the publication, not the cell, as the unit of inference.

In this work we combine these elements. We (i) build a database of published Li–SPAN voltage curves with metadata and provenance, following earlier efforts to extract battery data from the literature \[10\]; (ii) train a PINN of the continuum model that takes the discharge rate, five chemistry parameters and the cathode geometry as inputs, and test it on simulated cells with known parameters; (iii) introduce a model-free curve registration for cycling data and validate it against the PINN and against simulated aged cells; and (iv) apply both tools to the database with publications as the unit of inference. The analysis shows which cells the continuum model describes, how electrolyte and SPAN composition change the fitted and the model-free quantities, and what capacity fade consists of. Figure 1 summarizes the workflow.

![Workflow from the screened publications to the database and the three analyses: PINN fits of rate tests, curve registration of cycling tests, and midpoint and gap from charge and discharge curves](figures/fig1_workflow.png)

**Figure 1.** Workflow. Voltage curves from the literature are collected in a database and analyzed in three ways: rate tests are fitted with the PINN, cycling series are analyzed by curve registration, and cycles with both branches give a midpoint potential and a voltage gap. Counts refer to tests at room temperature, except the 171 cells with a rate test.

## 2. Methods

### 2.1 Database of published curves

We screened 542 publications on SPAN cathodes and classified them by the data they contain. Of these, 106 show voltage–capacity curves of one electrode at two or more currents, 175 at a single current, 17 report only scalar values, and 244 are reviews or out of scope. Data were extracted from the 297 publications with usable data. The database holds 2,933 cells and 8,001 digitized curves (4,203 discharge and 3,798 charge), with linked tables for materials, electrodes, cells, tests and curves. A cell is defined as one electrode with one electrolyte.

Extraction followed a written protocol (Supporting Information, Section S1) and was carried out with a large-language-model assistant under the supervision of the authors. Three rules of the protocol matter here. No value is estimated: a quantity that the publication does not give is recorded as not reported. Every value has a provenance record with file, page and location. Curves are digitized by code, from the vector paths of the figure when they exist (936 curves) and otherwise from the rendered image (7,055 curves); ten curves come from numerical data published with the article, and each digitized curve is overlaid on the original figure for checking. In total 5,732 curves passed all checks and 2,269 carry a quality flag.

The analyses use the 7,317 curves that give voltage against specific capacity with at least ten points. Two selection rules apply. First, only tests at room temperature are used, defined as a stated temperature between 15 and 35 °C or no stated temperature (6,769 curves). Second, cells with a lithium–indium alloy anode are excluded from every analysis of potentials, because their voltage scale is about 0.6 V below that of lithium.

### 2.2 Continuum model

We use the one-dimensional model of Simanjuntak et al. \[5\] for discharge. The cathode contains SPAN, carbon and binder, and pores filled with electrolyte; the lithium anode is a planar boundary. A bound S₄ chain is reduced in three sequential one-electron steps, the second and third of which release S²⁻ that precipitates as Li₂S:

```latex
\begin{aligned}
(1)\quad & \tfrac12\,\mathrm{PAN{-}S_4{-}PAN} + e^- + \mathrm{Li^+} \rightarrow \tfrac12\,\mathrm{PAN{-}S_3Li} + \tfrac12\,\mathrm{PAN{-}S_1Li}\\
(2)\quad & \tfrac12\,\mathrm{PAN{-}S_3Li} + e^- \rightarrow \tfrac12\,\mathrm{PAN{-}S_2Li} + \tfrac12\,\mathrm{S^{2-}}\\
(3)\quad & \tfrac12\,\mathrm{PAN{-}S_2Li} + e^- \rightarrow \tfrac12\,\mathrm{PAN{-}S_1Li} + \tfrac12\,\mathrm{S^{2-}}
\end{aligned}
```

Each step follows Butler–Volmer kinetics with an open-circuit potential that is linear in its reaction extent. The nominal step potentials are 2.20, 1.90 and 1.66 V, and the capacity is six electrons per chain (1,254 mAh per g of sulfur). The electrolyte follows Nernst–Planck transport. The governing equations, the parameters and the choices made where the original publication is ambiguous are given in Section S2. Steps 2 and 3 are treated as irreversible during discharge. The model has no hysteresis and does not describe charge.

### 2.3 Physics-informed neural network

The PINN represents the fields of the model (reaction extents, distribution of the reaction rate, salt concentration and electrolyte potential) with four fully connected networks of four hidden layers and 96 units each. Their inputs are position, time and a condition vector. The condition vector contains the discharge rate (0.08–3 C), five chemistry parameters and two geometry parameters. The chemistry parameters are the potentials of steps 2 and 3 relative to the previous step, two multipliers of the open-circuit slopes, and the rate constant of step 1. The geometry parameters are the cathode thickness (20–200 µm) and a factor that scales the SPAN volume fraction (1–5, which corresponds to a porosity from 0.87 to 0.37). The separator is a 25 µm polyolefin membrane. Three further parameters act analytically on the output: a common shift of the three potentials, a series resistance, and a utilization factor that scales the capacity axis.

The physical structure that is known exactly is built into the network. The reaction extents are ordered and start at zero, the reaction rate integrates to the applied current, the local potential is obtained by solving the Butler–Volmer relations, and the charge stored in the extents equals the charge passed. The remaining equations enter the loss as residuals: the three extent equations, Ohm’s law in the solid and in the electrolyte, the salt balance and the total salt inventory, with adaptive weights. No simulated voltage curve is used in training. A finite-volume solver of the same model provides only the duration of each discharge (6,569 simulations) and 96 reference discharges, of which 24 are used to select the checkpoint and 72 are kept as a test set. Training takes 300,000 optimization steps, about four days on one CPU core, and starts from the weights of an earlier PINN without geometry inputs. Details are in Section S3.

We describe the transport demand of a cell and current by the transport load Θ = I L / ε^1.5, where I is the current density, L the cathode thickness and ε the porosity. The PINN is trained for Θ up to 0.03 A/m and loadings up to 6 mg of sulfur per cm².

### 2.4 Fitting rate tests

For each cell we take the rate-capability test at room temperature with the largest number of currents and one discharge curve per current. The first cycle is never used. The model is fitted to the slowest and the fastest current inside the range of the PINN, and the discharge curves at the other currents are predicted without refitting (blind predictions).

Eight parameters are fitted: the utilization factor, the two relative step potentials, the two slope multipliers, the rate constant of step 1, the common potential shift, and the series resistance. The fit is a bounded least-squares problem on 80 points per curve, uniformly spaced in capacity up to 90% of the end capacity, with multiple starting points. The cathode geometry of each cell is given, not fitted. The sulfur loading is taken from the publication (95 of 128 cells). The thickness is used when reported; otherwise a typical cathode density is assumed, the fit is repeated at a lower and a higher density, and the spread is added to the uncertainty. Reported uncertainties combine the linearized standard deviation of the fit with the error floor of the PINN measured on simulated cells (Section 3.1). The resistance is reported per electrode area as the cell resistance Z.

We call a cell described when four conditions hold: the root-mean-square misfit of the two fitted curves is at most 25 mV; every blind prediction between the two fitted currents is within 25 mV; the PINN agrees with the finite-volume solver within 5 mV at the fitted parameters; and the utilization factor is physically plausible. Fitting one cell takes one to two minutes on one CPU core. Section S4 gives the bounds, the starting points and the validity flags.

### 2.5 Cycle analysis with the PINN

For cells with a rate fit and a cycling series, each published discharge curve of the series is fitted separately. The chemistry parameters and the resistance stay at the values of the rate fit. Two parameters are free: the fraction of sulfur that is still active and an additional voltage loss. The reference is the first cycle after the first that the model describes.

### 2.6 Curve registration and model-free measures

Most cycling series belong to cells without a rate test. For these we compare each discharge curve Vₙ(q) with a reference curve of the same cell at the same current:

```latex
V_n(q) \approx V_\mathrm{ref}(q/s) - \delta
```

The capacity scale s compresses the reference curve along the capacity axis and estimates the fraction of active material that is still accessible. The shift δ is a uniform additional voltage loss. Both are obtained by least squares between 5% and 90% of the end capacity of the curve. The reference is the first available cycle from cycle 10 on, for the reason given in Section 3.6. With the end voltage of the curve, s and δ predict its end capacity, so the capacity lost since the reference splits into a part from lost material, a part from the voltage loss (the cut-off is reached earlier), and a remainder that measures what the two numbers do not explain. Rates per 100 cycles are slopes over series that span at least 20 cycles.

For cycles with both branches we use two further measures, computed from the mean voltage between 10% and 80% of the end capacity of each branch. The midpoint is the average of the charge and discharge mean voltages and serves as a proxy for the equilibrium potential. The gap is their difference and contains hysteresis and polarization. In rate tests, the slope of the mean charge voltage against the current density gives a charge-branch resistance that is independent of the PINN fits, which use discharge curves only.

### 2.7 Statistics

Publications are the unit of inference. Continuous outcomes are analyzed with linear mixed models with a random intercept per publication, and binary outcomes with logistic regression clustered by publication. Two groups are compared with a Mann–Whitney test on the medians of each publication, complemented by a permutation of the group labels between publications. Intervals of medians are obtained by resampling publications. Comparisons inside a publication use sign tests. When many factors are screened, we report false-discovery-rate q-values \[11\]. All intervals are 95% intervals.

## 3. Results and discussion

### 3.1 Accuracy of the PINN and recovery of known parameters

**Agreement with the solver.** Outside the steep end of the discharge, the selected PINN reproduces the finite-volume voltage with a root-mean-square error of 0.64 mV on the 24 selection cases and 4.5 mV on the 72 test cases (worst case 21.8 mV). The end of discharge is placed within 0.24% of the capacity. The error depends on the cell and the current and hardly on the chemistry (Figure 2a). It is at most 0.5 mV for a transport load Θ up to 0.0012 A/m, 2–4 mV between 0.002 and 0.006 A/m, about 11 mV at 0.008 A/m and about 21 mV at 0.024 A/m. At high transport load the PINN underestimates the polarization of the electrolyte, and the error is a nearly constant offset along the discharge, equivalent to a missing series resistance of 2–2.5 Ω cm². The accuracy criterion that we set before training (test mean below 2 mV and every test case below 5 mV) is therefore not met for thick electrodes at high current. Most published cells lie outside that region: the median transport load of the fitted cells at their fastest fitted current is 0.0023 A/m, and 84% are below 0.006 A/m.

**Recovery of known parameters.** The relevant question for a literature study is whether a fit returns the right parameters. We simulated 20 cells with the finite-volume solver, combining four sets of chemistry parameters with five cathode geometries (30–140 µm, 0.46–3.22 mg of sulfur per cm²), and fitted them at 0.2 and 2 C exactly as literature cells. With the true geometry, the errors of the three step potentials are 1.5, 2.0 and 4.6 mV, the error of the rate constant is 3.7% and that of the cell resistance 2.2 Ω cm² (Figure 2b). An earlier PINN trained for a single cell geometry gives 12.7, 16.0 and 51.7 mV, 74% and 13.5 Ω cm² on the same curves. When only the sulfur loading is known and a typical cathode density is assumed, as for most publications, the errors are 3.3, 1.9 and 5.2 mV, 6.7% and 5.8 Ω cm².

Two observations are important for the interpretation of literature fits. First, a wrong geometry is not visible in the quality of the fit: the single-geometry PINN fitted most of the simulated cells within a few millivolts while returning biased parameters. A good fit does not prove that the parameters are right. Second, the error of the PINN at high transport load ends up in the resistance (+2.4 to +3.1 Ω cm²) and in the common potential shift, and not in the chemistry parameters. Fits with a transport load above 0.006 A/m are flagged. One fitted cell lies above 0.03 A/m, outside the trained range, and is not among the described cells.

**Physical interpretation.** Thickness and porosity set the ohmic and concentration polarization of the electrolyte in the cathode. A model that ignores them assigns this polarization to the kinetics and the potentials of the reactions. Including the geometry therefore separates transport limitations from differences in reaction kinetics and potentials.

![Error of the PINN against the transport load, and error of the recovered step potentials with and without the cathode geometry](figures/fig2_pinn_accuracy.png)

**Figure 2.** Accuracy of the PINN. (a) Error of the PINN voltage against the finite-volume solver for the 96 reference discharges, as a function of the transport load Θ = I L / ε^1.5. The shaded band contains 80% of the fitted literature cells and the dashed line marks their median. (b) Root-mean-square error of the recovered step potentials for 20 simulated cells with known parameters, for a PINN trained for one fixed cell geometry (labelled network v4) and for the PINN with the geometry of each cell (network v5).

### 3.2 Which published cells the continuum model describes

**From the database to described cells.** The database contains 171 cells with discharge curves at two or more currents. For 141 of them a pair of curves inside the rate range of the PINN could be fitted. Eight of these cells have no rate test at room temperature and five have a lithium–indium anode, which leaves 128 cells from 69 publications. The fit reproduces the two calibration curves within 25 mV for 94 cells (median misfit of all cells 16 mV). The blind predictions are the stricter test: 54 cells from 36 publications meet all criteria and are called described. Figure 3a shows an example \[12\]. The fit of the two calibration currents has a misfit of 13 mV and the prediction at the intermediate current an error of 21 mV, whereas the prediction at twice the highest fitted current fails (87 mV). Predictions outside the fitted range are unreliable in general (Figure S4), which is why only predictions between the fitted currents are used as a criterion.

**Sulfur loading.** The share of described cells depends strongly on the sulfur loading (Figure 3b). Among the 95 fitted cells with a reported loading, the model describes 62% of the cells in the lowest quartile (below 0.64 mg/cm²), 48% and 46% in the two middle quartiles, and 12% in the highest quartile (above 1.83 mg/cm²). A logistic model clustered by publication gives an odds ratio of 0.34 per e-fold of loading (0.17–0.69, p = 0.003). The single-geometry PINN gave the same dependence, so it is not an artifact of the geometry inputs.

A check that needs no model points in the same direction. In the rate tests of 115 cells from 62 publications, each curve was registered on the slowest curve of the same test. At five times the slowest current the capacity is 0.86 of its slow value, and the curve is also compressed along the capacity axis (median capacity scale 0.92). In 44% of the cells the capacity scale is below 0.90, whereas simulated cells of the continuum model stay between 0.92 and 1.01. About four in ten published cells therefore lose accessible capacity with increasing current faster than the model can produce, and the misfit of the PINN grows with this loss (rank correlation −0.39, p < 0.001, 94 cells).

**Electrolyte class.** The differences between electrolyte classes are smaller. The model describes 26 of 62 carbonate cells, 14 of 30 dilute-ether cells and 6 of 9 cells with a localized high-concentration electrolyte (LHCE). The odds ratio of LHCE against carbonate is 2.8 (1.0–7.9, p = 0.057). Table S7 lists all classes.

**Parameters of the described cells.** The medians of the three step potentials are 2.21, 1.97 and 1.57 V, and the median cell resistance is 48 Ω cm² (41 cells with a reported loading). The fitted utilization has a median of 1.28 relative to the six-electron capacity of the model (43 cells with capacities per mass of sulfur). Published cells thus deliver more capacity per gram of sulfur than the model assumes. The step potentials vary more between cells of one publication than between publications (standard deviations of 61 and 1 mV for step 1), whereas the resistance varies mainly between publications (64 against 44 Ω cm²).

**Physical interpretation.** Heavily loaded electrodes bring limitations that the one-dimensional model does not contain, most plausibly slow transport inside SPAN particles or in poorly wetted pores. The fitted parameters are therefore more reliable for cells with a low sulfur loading, and the fraction of described cells is itself a result: the continuum model in its present form explains the rate behavior of fewer than half of the published cells.

![Example of a fitted rate test with blind predictions, and share of described cells by quartile of sulfur loading](figures/fig3_rate_fits.png)

**Figure 3.** Fits of published rate tests. (a) Example of a described cell: carbonate electrolyte, data of ref 12. Dots are digitized data, solid lines the fit of the two calibration currents and dashed lines blind predictions. (b) Share of cells fitted within 25 mV and share of described cells by quartile of sulfur loading (95 cells).

### 3.3 Cell resistance: an independent check and the effect of the electrolyte

**Check with charge curves.** The fits use discharge curves only. The charge curves of the same rate tests give an independent resistance from the slope of the mean charge voltage against the current density. The fitted cell resistance follows this charge-branch resistance with a rank correlation of 0.57 for all fitted cells with charge curves (56 cells, 33 publications), 0.70 for the cells fitted within 25 mV (46 cells) and 0.79 for the described cells (28 cells, 19 publications; Figure 4a). The criteria for a described cell thus select the cells whose resistance can be trusted. The fitted value is lower than the charge-branch value (median ratio 0.59 for described cells), because the fit assigns part of the polarization to the kinetics of step 1 (Section 4).

**Same cathode, different electrolyte.** The cleanest comparison in the database is between two cells of one publication that share the cathode and the protocol and differ only in the electrolyte or in an additive. Errors in geometry and protocol cancel in the difference. Sixteen such pairs of described cells exist in 11 publications, and in 13 of them the fitted resistance differs by more than two standard deviations. Figure 4b shows six examples, one per publication \[12–17\]. In each pair the cell resistance differs by 20 to 164 Ω cm². The lower value belongs to the cell with the Li₂Se additive \[13\], the LHCE rather than the high-concentration electrolyte \[14\], the two additives \[15\], the carbonate rather than the ether electrolyte \[12\], the ionic-liquid additive \[16\], and LiFSI rather than LiPF₆ \[17\]. The step potentials change less: the potential of step 2 moves by about 50 mV in two of the six pairs and by less than 30 mV in the others.

The charge curves confirm these differences. In the 10 pairs with charge curves, the difference in the charge-branch resistance has the same sign as the fitted difference in 9 (rank correlation 0.70, p = 0.025). The exception is a pair whose fitted difference is not significant. Table S9 lists the 16 pairs.

**Physical interpretation.** In the terms of the model, most electrolyte and additive effects reported for a given SPAN cathode act on a series resistance, such as the interphases and contacts of the cell, rather than on the potentials of the sulfur reduction.

![Fitted cell resistance against the charge-branch resistance, and change of the fitted resistance in six pairs of cells with the same cathode](figures/fig4_resistance.png)

**Figure 4.** Cell resistance. (a) Fitted cell resistance from discharge curves against the resistance obtained from the charge curves of the same rate test; the line marks equality. Cells with a fitted resistance below 1 Ω cm² are drawn at 1 Ω cm². (b) Change of the fitted cell resistance for six pairs of cells with the same cathode in the same publication \[12–17\]; error bars are ±2 standard deviations.

### 3.4 Reaction potentials: electrolyte and SPAN composition

**Electrolyte class.** We compared the fitted parameters of the 54 described cells between electrolyte classes with a mixed model, using carbonate as the reference (Figure 5a). The potential of step 1 is 47 mV higher in dilute ether electrolytes (14–80 mV, p = 0.005). LHCE and other liquid electrolytes do not differ from carbonate (+25 mV, p = 0.34; +10 mV, p = 0.80). The potentials of steps 2 and 3 show no difference between classes, and neither does the cell resistance (dilute ether +46 Ω cm², p = 0.14; LHCE +67 Ω cm², p = 0.07). Step 1 is the first reduction of the bound sulfur chain, which opens a sulfur–sulfur bond. A possible reading is that the solvation of Li⁺ and the interaction of the electrolyte with SPAN influence this first reduction, while the later steps are less sensitive to the electrolyte.

This result needs a caveat. The fitted step potentials describe the discharge branch. SPAN has a voltage gap of about 0.3 V between charge and discharge even at low current (Section 3.7), which the model does not contain, and across the cells fitted within 25 mV none of the three fitted potentials follows the model-free midpoint potential (rank correlations of 0.13, 0.01 and 0.01; 76 cells). Statements about the potential of the material are therefore better tested with the midpoint, as follows.

**Sulfur content of SPAN.** The midpoint potential is available for 302 cells from 140 publications (one value per cell, at a cycle between 5 and 50). It rises with the sulfur content of the SPAN by 3.9 mV per wt % (2.2–5.6, p < 0.001; 246 cells with a reported sulfur content, 113 publications; Figure 5b). The median is 1.95 V below 35 wt % of sulfur and 2.06 V above 50 wt %, a difference of about 100 mV over the range of published materials. Both branches rise (charge +4.9 and discharge +3.1 mV per wt %) and the gap between them does not change (p = 0.37), so the trend is a shift of the potential and not a change of the polarization. The slope is similar for SPAN without a dopant or additive (+4.2 mV per wt %), for sulfur contents between 35 and 55 wt % (+4.4) and for the medians of each publication (+3.7; rank correlation 0.49). Table S10 lists eight versions of the test.

The synthesis temperature alone is not significant in this sample (−0.14 mV per °C, p = 0.17; 254 cells, 120 publications). In a joint model the sulfur content keeps its effect (+3.6 mV per wt %, p < 0.001) and the temperature has none (p = 0.54). The two variables are linked (rank correlation −0.40), because a higher synthesis temperature generally leaves less sulfur in the material. The corresponding fit-based trend, the potential of step 2 against the synthesis temperature, has the same sign but is not significant (−0.19 mV per °C, p = 0.10; 49 cells).

The relationship is strong across publications and weak inside them. In the 26 publications that report several sulfur contents, the pooled slope has the same sign and size (+3.0 ± 1.4 mV per wt %, p = 0.04), but only 13 of the 26 show a positive slope, because the sulfur contents inside one study differ little.

**Dopants.** One pair of described cells isolates a material effect: in ref 18, tellurium doping instead of selenium doping lowers the fitted potential of step 2 by 195 ± 24 mV at nearly the same resistance (−8 ± 4 Ω cm²). Across the database, SPAN doped with selenium or tellurium has a midpoint 30 mV below unmodified SPAN, but the difference is not significant with publications as the unit (p = 0.10) and disappears when the sulfur content is included (p = 0.33). A general effect of these dopants on the potential is not established.

**Physical interpretation.** The sulfur content may reflect differences in sulfur bonding and chain length within SPAN, which would change the reduction potential. Higher synthesis temperatures reduce the sulfur content, which could partly explain the lower potentials observed for SPAN prepared at higher temperature in our previous experimental study \[19\]. A synthesis series with the same precursor, several temperatures and measured sulfur contents would settle whether the relation holds within one laboratory.

![Differences of the step-1 potential and the cell resistance between electrolyte classes, and midpoint potential against the sulfur content of SPAN](figures/fig5_potentials.png)

**Figure 5.** Potentials. (a) Difference of the fitted step-1 potential and of the cell resistance between electrolyte classes, with carbonate as the reference; horizontal lines are 95% intervals. (b) Midpoint potential against the sulfur content of the SPAN for 246 cells; squares are medians of each sulfur-content range.

### 3.5 Capacity fade during cycling

**Cycle analysis with the PINN.** The database contains 86 cycling series from cells with a rate fit (77 cells, 47 publications). In 47 of them the PINN describes a reference cycle and at least one later cycle (116 later cycles, median misfit 17 mV). The other series cannot be analyzed, mostly because the cycling current lies at the edge of the rate range of the PINN or because the model does not reproduce the curves. Figure 6a shows an example, an ether-electrolyte cell cycled at 400 mA/g \[12\]. Each curve is fitted independently with two parameters while the chemistry stays fixed. Between cycles 100 and 800 the fraction of active sulfur decreases by 25% and the additional voltage loss increases by 42 mV. In simulated aged cells with known loss of active material and known resistance growth (three geometries, three sets of chemistry parameters, two currents), this analysis recovers the active fraction within 0.4 percentage points and 93–99% of the imposed voltage loss (Figure S6).

**Curve registration.** The registration needs neither a model nor a rate test. We validated it in two ways. In 54 simulated aged states it recovers the fraction of active material within one percentage point. On the 116 cycles that the PINN describes (45 cells), the two methods agree with correlation coefficients of 0.95 for the active material and 0.98 for the voltage loss (Figure 6b). One difference remains: the registered voltage loss also contains the kinetic cost of passing the same current through less active material, which the PINN separates from resistance growth. With the registration the analysis extends to 273 series from 253 cells and 128 publications, with a median misfit of 7 mV.

**Fade is loss of accessible active material.** In the 125 series from 74 publications that lost at least 10% of their capacity, the median share of the lost capacity attributed to active material is 97% (quartiles 85–104%; interval of the median 93–99%, resampling publications). The share attributed to the additional voltage loss, which makes the cell reach the cut-off earlier, is 8% (quartiles 4–14%). The capacity that remains follows the fraction of active material closely (Figure 7a), and the share is similar in every electrolyte class (86–99%). Typical rates are 6.3% of the active material and 43 mV per 100 cycles. These rates decrease with the length of the test, from 8.8% per 100 cycles for tests of 20–60 cycles to 2.1% for tests longer than 400 cycles, so rates must be compared between tests of similar length.

**The additional voltage loss is a polarization.** For cycles with both branches we compared the mean charge and discharge voltages with those of the reference cycle (483 later cycles, 228 series, 113 publications). When the discharge voltage changes by 20 mV or more (375 cycles), the charge voltage moves in the opposite direction in 90% of the cases, and in most cycles of 90 of 102 publications (Figure 7b). The median discharge voltage falls by 44 mV and the median charge voltage rises by 64 mV, so the gap grows by 104 mV while the midpoint moves by only 9 mV. The voltage lost on discharge is therefore a growing polarization, from resistance or slower kinetics, and not a fall of the equilibrium potential.

**Physical interpretation.** Most of the lost capacity is associated with material that becomes electrochemically inaccessible, rather than with a cut-off that is reached earlier. The analysis does not identify the microscopic cause, which could be electronic isolation, loss of sulfur from the cathode or passivation. The capacity scale can be read as active material only when the curve keeps its shape, which holds from about cycle 10 on (Section 3.7).

![Discharge curves at cycles 100 to 800 with PINN fits, and agreement of curve registration with the PINN fit](figures/fig6_cycle_analysis.png)

**Figure 6.** Cycle-by-cycle analysis. (a) Discharge curves of an ether-electrolyte cell at cycles 100 to 800 (dots, data of ref 12) with PINN fits (lines), and the two fitted quantities: fraction of active sulfur and additional voltage loss relative to cycle 100. (b) Curve registration against the PINN fit for the same 116 cycles of 45 cells: active material left and additional voltage loss.

![Capacity left against active material left for 273 series, and change of the charge voltage against the loss of discharge voltage](figures/fig7_fade.png)

**Figure 7.** Capacity fade in the database. (a) Capacity left against the fraction of active material from curve registration at the last cycle of 273 series; points below the line have also lost capacity through the additional voltage loss. (b) Change of the mean charge voltage against the loss of mean discharge voltage relative to the reference cycle; in the shaded quadrant the two branches move apart.

### 3.6 Factors associated with the loss of active material

We screened 14 properties of the cells against the rates of active-material loss, capacity loss and voltage loss in the 263 series that span at least 20 cycles (124 publications; 48 tests, Table S12).

**Modification of the material.** Only one factor passes the correction for multiple tests: whether the SPAN contains a dopant or another additive. Such modified SPAN loses 2.5% of its accessible active material per 100 cycles, against 7.9% for unmodified SPAN (74 and 189 series from 40 and 97 publications; p = 0.0015, q = 0.018; Figure 8). The difference remains after adjusting for the length of the test, the reference cycle and polymer or solid electrolytes (p = 0.001).

The group of modified materials is heterogeneous. For SPAN that contains selenium or tellurium the median is 2.9% (37 series, 19 publications; p = 0.02 against unmodified SPAN). For SPAN with other modifiers, such as metal sulfide or oxide particles, carbon nanotubes or graphene, iodine, phosphorus and surface coatings, it is 2.4% (37 series, 21 publications; p = 0.02). The two subgroups cannot be distinguished from each other, so the data do not single out doping in the strict sense.

The association also holds inside publications. In the 11 publications that cycle a modified and an unmodified SPAN in the same electrolyte, the modified material retains more active material in all 11 (median difference 7.6 percentage points; sign test p = 0.001). Three of these publications use selenium or tellurium and eight use other modifiers. The additional voltage loss of the modified cells is not consistently lower (p = 0.55).

**Electrolyte class.** No electrolyte class shows an advantage across publications. Carbonate cells lose 5.2% and all other cells 6.9% of their active material per 100 cycles (135 and 128 series, 76 and 64 publications; p = 0.31; interval of the difference of medians −3.3 to +6.0 percentage points). Among liquid electrolytes the medians are 5.2% and 5.4%. Polymer and solid electrolytes may lose more (9.7%; p = 0.048 with publications as the unit, but p = 0.32 when the labels are permuted between publications; 10 publications), which we regard as weak evidence.

This does not mean that the electrolyte is unimportant. Inside a publication, the better of two electrolytes on the same cathode keeps 23 percentage points more capacity at the last common cycle (24 pairs, 13 publications), and essentially all of this difference is active material. The two statements are reconciled by the role of each cell in its publication. In the 13 publications that cycle a carbonate and another liquid electrolyte, the carbonate cell loses more active material in 10. In studies of new electrolytes, carbonate is the baseline to be improved; in studies of materials, it is the standard electrolyte of the best cell. An electrolyte class in a literature database is therefore not a treatment, and comparisons across publications can have the opposite sign of comparisons inside them.

This point was learned from an error. In the 42 series with a trend that the PINN could analyze (28 publications), carbonate cells lost 1.0% and the others 5.4% of their active sulfur per 100 cycles (p = 0.007 by series, p = 0.049 by publication). The difference did not hold in the 263 series of the full database (Figure S9). The subset that a model can analyze is not a random sample of the literature, which is a strong argument for pairing any model-based result with a model-free measure that covers all the data.

**Physical interpretation.** Dopants and additives may improve the chemical or structural stability of SPAN, or its electronic contact, and help sulfur remain electrochemically accessible during cycling. That chemically different modifiers show a similar benefit suggests a common cause, but it may also reflect that a modified material is the subject of its publication and is tested under favorable conditions. The evidence is observational. The agreement of the comparisons across and inside publications nevertheless makes this the most robust association with fade in the database.

![Loss of active material per 100 cycles for modified and unmodified SPAN and for carbonate and other electrolytes](figures/fig8_fade_factors.png)

**Figure 8.** Loss of active material per 100 cycles from curve registration. Left: SPAN with a dopant or additive (modified) and unmodified SPAN. Right: carbonate and all other electrolytes. Each point is one cycling series, and horizontal lines are medians; values beyond the axis are drawn at its edge. The p-values use publications as the unit.

### 3.7 First cycles and voltage hysteresis

The charge curves and the first cycles, which the model does not describe, give three further results. They also define where the methods above can be applied.

**First discharge.** For 319 cells from 153 publications the database has the first cycle and a cycle between 2 and 5 of the same test. The first discharge delivers 1.32 times the capacity of the second (quartiles 1.24–1.47), so 24% of it is not recovered. Its median is 1,818 mAh per g of sulfur, and 73% of the cells exceed the theoretical capacity of sulfur. From the first to the second cycle the mean discharge voltage rises by 269 mV, whereas the mean charge voltage rises by only 33 mV (121 cells with both branches). The first discharge thus follows a path that is not repeated (Figure S7). In dilute ether electrolytes with LiNO₃ the ratio of the first to the second discharge capacity is 1.81 (38 cells, 18 publications), against 1.27 without LiNO₃ (15 cells, 10 publications; p = 0.001). Without LiNO₃, carbonate and other electrolytes do not differ (1.29 and 1.31). SPAN cells are discharged to about 1.0 V, where LiNO₃ is reduced, so part of the first discharge of those cells is not due to SPAN.

**Cycles 2 to 10.** SPAN continues to change after the first discharge. In series referenced at cycle 2 or 3 (106 series, 64 publications), the capacity has fallen to 0.96 by cycles 4–15, while the registered curve has moved up by 27 mV and is stretched along the capacity axis. The capacity balance of the registration does not close in these cycles (remainder −0.10), whereas it closes when the reference is cycle 10 or later (0.00 ± 0.01). With both branches (80 series, 48 publications), the discharge voltage rises by 78 mV between cycle 2 and cycles 4–15 and the charge voltage also rises, by 54 mV. This is a shift of the potential of both branches and not a lower polarization. For this reason the registration uses a reference at cycle 10 or later, and the PINN analysis uses the first cycle that the model describes.

**Hysteresis.** In rate tests with both branches (98 cells, 53 publications), the gap between the mean charge and discharge voltages is 0.36 V at the slowest current (quartiles 0.28–0.45 V). Extrapolated to zero current it is 0.32 V (0.28–0.38 V; 58 cells). In these tests the gap does not depend on the sulfur content, the synthesis temperature or doping with selenium or tellurium. The continuum model has no hysteresis, so the discharge branch lies about 0.16 V below the midpoint even at zero current. This is why the fitted step potentials are parameters of the discharge branch and not equilibrium potentials, and why the model cannot describe charge by reversing the current. A model of both branches would need a description of this hysteresis.

## 4. Limitations

**Scope of the model.** The continuum model describes the discharge of a cell with a lithium anode and a liquid electrolyte at room temperature, in one dimension. It has no hysteresis, it does not describe the first cycles, and it describes the rate behavior of 54 of the 128 fitted cells. Results that rest on the fitted parameters apply to these cells, which have a lower sulfur loading than the literature as a whole.

**Meaning of the fitted parameters.** The cell resistance and the rate constant of step 1 share the polarization. Across the 94 cells fitted within 25 mV the two are correlated (rank correlation 0.58), and 21% of all fits (13% of the described cells) return a resistance below 1 Ω cm² together with a low rate constant. For the five of these cells that have charge curves, the charge-branch resistance is 44 Ω cm². For such cells the split between resistance and kinetics is arbitrary, and a total polarization at a reference current would be a more robust quantity than the resistance alone. Impedance values reported in the publications do not provide a test: only 16 fitted cells have a reported impedance and an electrode area (rank correlation 0.26, p = 0.33). The fitted step potentials are parameters of the discharge branch (Section 3.7).

**Accuracy of the PINN and geometry.** The PINN does not meet its accuracy criterion for thick electrodes at high current; in that region its error enters the fitted resistance. The cathode thickness is reported for only 14 of the 128 fitted cells, so the cathode density is assumed for the others, and the loading is not reported for 33 cells.

**Data.** The curves are digitized from figures and 28% carry a quality flag. Published cells are those that work, and the pairs of cells inside a publication were chosen by its authors to show an improvement, so the size of the differences inside publications is biased upward. The capacity scale of the registration is not a measurement of sulfur: it can be read as active material only while the curve keeps its shape. The midpoint potential is taken at one current and one cycle per cell.

**Errors found during the analysis.** Four errors of selection or classification were found and corrected. We report them because they changed conclusions and because errors of this kind are likely in any automated analysis of the literature.

1. *Test temperature.* The choice of the rate test did not consider its temperature. Eleven of 141 fitted cells had used a test at −20, −10, 60 or 70 °C.
2. *Voltage reference.* Five fitted cells have a lithium–indium anode \[21,22\], so their voltage is about 0.6 V lower, and they had been counted as cells that the model does not describe.
3. *Material label.* The first rule that labelled a SPAN as doped treated every entry other than an exact “none” as a dopant, which counted undoped control samples as doped, and it matched the symbols of selenium and tellurium inside unrelated words.
4. *Subset selection.* A difference between electrolyte classes found in the series that the PINN could analyze did not hold in the full database (Section 3.6).

The first two errors had produced two statements that we withdraw: that polymer and solid electrolytes add several hundred Ω cm² of resistance, and that cells with a solid electrolyte are never described. One publication \[20\] has rate tests at −10 and 22 °C. The difference in resistance between its two electrolytes keeps its sign and size at both temperatures (−51 ± 8 and −66 ± 14 Ω cm²), but the difference in the potential of step 2 changes sign (+53 and −48 mV). The fitted potentials absorb the low-temperature polarization, which is a further reason to read them with care. The third error changed the comparison of Section 3.6 only slightly (2.7% against 7.9% before the correction, 2.5% against 7.9% after), but it showed that the group is broader than doping.

**Exploratory character.** The hypotheses were not fixed before the data were examined, many comparisons were made, and associations across publications are observational. We regard three results as the best supported, because each is confirmed inside publications or by data that the method did not use: capacity fade is loss of accessible active material; the fitted cell resistance agrees with the charge curves; and modified SPAN loses active material more slowly. The effect of ether electrolytes on the first step and the relation between potential and sulfur content should be confirmed with new data.

## 5. Conclusions

1. **Cathode geometry.** A PINN of the Li–SPAN continuum model that takes the thickness and porosity of each cathode as inputs recovers the reaction potentials of simulated cells within 1.5–4.6 mV, against 13–52 mV for a PINN trained for one cell geometry. A good fit alone does not show that the parameters are right.
2. **Reach of the model.** At room temperature the model describes 54 of 128 published cells with a rate test. The fraction falls from 62% to 12% between the lowest and the highest quartile of sulfur loading, which points to transport limitations that the model does not contain.
3. **Cell resistance.** When the same SPAN cathode is tested with different electrolytes or additives, the main change is the fitted cell resistance (20–164 Ω cm² in six pairs). Charge curves, which the fits never used, confirm the fitted resistance (rank correlation 0.79 for described cells) and the direction of the change in 9 of 10 pairs.
4. **Electrolyte and potential.** Dilute ether electrolytes are associated with a 47 mV higher fitted potential of the first reduction step. No other effect of the electrolyte class on the potentials is established.
5. **SPAN composition.** The midpoint potential rises by 3.9 mV per wt % of sulfur in SPAN across 113 publications. The synthesis temperature has no effect of its own in the same sample. Inside publications the evidence is weak.
6. **Capacity fade.** In 125 cycling series from 74 publications, a median of 97% of the lost capacity is active material that becomes inaccessible. The additional voltage loss is a growing polarization: charge and discharge voltages move apart in 90% of the cases.
7. **Modified SPAN.** SPAN with a dopant or another additive in the material loses 2.5% of its active material per 100 cycles, against 7.9% for unmodified SPAN, and it retains more active material in all 11 publications that compare both in the same electrolyte. No electrolyte class shows an advantage across publications, although the electrolyte matters inside each publication.
8. **Method.** A model-based analysis of the literature should be paired with a model-free measure that covers all the data, and publications should be the unit of inference. Both practices changed conclusions in this work.

## Data and code availability

*Placeholder, to be confirmed by the authors before submission.* The trained PINN, the fitting tool and the analysis scripts are available in the project repository \[link to be added\]. Every number in this manuscript is produced by the scripts listed in Section S10 of the Supporting Information. The database of metadata, provenance records and derived tables will be released with the article. The release of the digitized curves is pending approval.

## Author contributions

*Placeholder.* To be completed by the authors.

## Acknowledgments

*Placeholder.* Funding: \[to be added by the authors\]. Portions of this research were conducted with the advanced computing resources provided by Texas A&M High Performance Research Computing.

## Declaration of the use of artificial intelligence

*Placeholder, to be adapted to the policy of the journal.* A large language model (Claude, Anthropic) was used to extract data from the publications following the protocol of Section S1, to write and run analysis code, and to prepare drafts of the text and figures. The authors reviewed the results and take responsibility for the content.

## References

References 1–5 and 12–22 are taken from the metadata of the database (first author, journal, year and DOI); full author lists are to be completed. Reference 6 comes from the earlier draft in the repository. References marked \[verify\] were written from memory.

1. Wang et al., Adv. Mater. 14, 963 (2002). A novel conductive polymer–sulfur composite cathode material for rechargeable lithium batteries.
2. Fanous et al., Chem. Mater. (2011), doi:10.1021/cm202467u.
3. Wei et al., J. Am. Chem. Soc. (2015), doi:10.1021/jacs.5b08113.
4. Wang et al., ACS Energy Lett. (2018), doi:10.1021/acsenergylett.8b01945.
5. E. K. Simanjuntak, T. Danner, P. Wang, M. R. Buchmeiser, A. Latz, Electrochim. Acta 497, 144571 (2024), doi:10.1016/j.electacta.2024.144571.
6. M. Raissi, P. Perdikaris, G. E. Karniadakis, J. Comput. Phys. 378, 686 (2019).
7. G. E. Karniadakis et al., Nat. Rev. Phys. 3, 422 (2021). \[verify\]
8. M. Dubarry, C. Truchot, B. Y. Liaw, J. Power Sources 219, 204 (2012). \[verify\]
9. C. R. Birkl, M. R. Roberts, E. McTurk, P. G. Bruce, D. A. Howey, J. Power Sources 341, 373 (2017). \[verify\]
10. S. Huang, J. M. Cole, Sci. Data 7, 260 (2020). \[verify\]
11. Y. Benjamini, Y. Hochberg, J. R. Stat. Soc. B 57, 289 (1995). \[verify\]
12. Chen et al., Nat. Commun. (2019), doi:10.1038/s41467-019-08818-6.
13. Wu et al., ACS Appl. Energy Mater. (2023), doi:10.1021/acsaem.3c00815.
14. Chen et al., Angew. Chem. Int. Ed. (2024), doi:10.1002/anie.202422791.
15. Guo et al., Chin. Chem. Lett. (2024), doi:10.1016/j.cclet.2023.108622.
16. Qin et al., ACS Energy Lett. (2024), doi:10.1021/acsenergylett.4c00859.
17. Chen et al., Electrochim. Acta (2018), doi:10.1016/j.electacta.2018.06.093.
18. Wang et al., Chem. Eng. J. (2024), doi:10.1016/j.cej.2024.150300.
19. Wang et al., Nat. Mater. 25, 791 (2026). \[citation as recorded in the project notes; to be confirmed by the authors\]
20. He et al., ACS Energy Lett. (2022), doi:10.1021/acsenergylett.2c01093.
21. Zhang et al., Energy Storage Mater. (2019), doi:10.1016/j.ensm.2018.12.010.
22. Zhang et al., Nano Energy (2020), doi:10.1016/j.nanoen.2020.105083.

To be added: applications of PINNs and surrogate models to battery models and parameter estimation; reviews of SPAN cathodes and of electrolytes for Li–SPAN cells.
