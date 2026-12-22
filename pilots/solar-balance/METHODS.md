# Methods and audit trail

## Scope and related work

[Wright et al. (2014)](https://arxiv.org/abs/1408.1134) discuss energy supply and disposal in technosignature searches. [Bahcall (2001)](https://arxiv.org/abs/hep-ph/0108148) develops the solar luminosity constraint. [Noerdlinger (2008)](https://arxiv.org/abs/0801.3807) already considers photons, neutrinos, wind and possible exotic energy loss in solar orbital dynamics. These ideas have precedents.

The specific experiment here fixes the same missing photon power for two different destinations and asks whether a neutrino measurement and an orbital measurement could separate them. It checks that contrast against a change in the wind correction, measures confusion in injection trials and calculates an experimental precision target. We make no claim of priority.

The [plan](plan.md) was recorded after reviewing the published measurements and inspecting plot geometry, before numerical extraction and calculations. Its [time](plan.time) and [hash](plan.sha256) document local order only. The 25% comparison, continuous optimization and power target are supplementary checks.

## Physical accounting

Let $L$ denote the observed photon luminosity inferred assuming isotropic emission. Consider a compact system well inside the orbits used for ranging. The collector removes the same fractional light in all directions. Any export is directed away from our line of sight, has zero net momentum and escapes the orbital region. The storage reservoir stays inside that region, with negligible leakage during the measurement interval. We approximate the central monopole and ignore higher multipoles, dynamical back reaction and changes in stellar structure. The system operates at steady rates over the measurement windows. These assumptions specify a test of energy accounting. They do not establish that storage of this scale is technically feasible.

In units of $L$, let $x$ be unobserved power leaving the system, $s$ the rate of storage, and $n$ a natural heat imbalance. Define $q=x+s$. In the baseline $n=0$ and

$$
H=1+x+s+n .
$$

$H$ denotes nuclear heat supplied to the star inferred from neutrino counts. The energy that neutrinos themselves carry off is a separate quantity $kH$. All diverted fractions are relative to observed light. At $q=0.15$ the fraction of heat diverted is $0.15/1.15$, about 13.0%. Starlight intercepted and then reradiated into our bolometric measurement is already part of $L$.

Use fractional rates in units of $10^{-14}$ per Julian year. Define $D=-d\ln(GM)/dt$ as positive for a declining gravitational parameter, $g=\dot G/G$, $P=L/(Mc^2)$ in the same units, $W$ the positive wind loss and $A$ positive infall. Then

$$
D=P(1+kH+x)+W-A-g,\qquad
\widehat{x}=\frac{D-W+A+g}{P}-1-kH .
$$

The storage term does not appear separately in $D$ because the retained energy still gravitates. This is a secular mass-loss approximation, not a fit to tracking residuals. An unknown positive $g$ can hide export. A changing internal heat reservoir can mimic storage. A natural escaping energy channel can mimic export exactly.

Holding $H$ and $D$ fixed, an increase of $x$ by $b$, a decrease of $s$ by $b$ and a decrease of $W$ by $Pb$ leave both measurements unchanged. For the target split, only **1.014** rate units of wind adjustment are needed. The two wind estimates differ by **2.503**. That degeneracy survives perfect measurements of the two observables if the nuisance terms remain unknown.

## Reconstructing nuclear heat

[M. C. Gonzalez-Garcia, M. Maltoni, J. P. Pinheiro and A. M. Serenelli (2024)](https://arxiv.org/abs/2311.16226v2), [JHEP 02 (2024) 064](https://doi.org/10.1007/JHEP02(2024)064), Table 1, Eqs. 2.3–2.4 and 3.5–3.8. The fit omits the photon luminosity prior while retaining the authors' fixed CNO ratios and pep/pp constraint. Imposing the luminosity constraint would remove the discrepancy we wish to test.

[measure.py](measure.py) reads the coefficients $\alpha_i$ and the eight central fluxes $\Phi_i$ in physical units from the versioned PDF. As a cross-check it separately multiplies the reduced flux factors by their reference fluxes. With photon flux $F=8.4984\times10^{11}$ MeV per square centimeter per second, we use

$$
H=\frac{\sum_i\alpha_i\Phi_i}{F},\qquad
kH=\frac{\sum_i(Q_4/2-\alpha_i)\Phi_i}{F}.
$$

The second expression uses the simplified two-neutrino helium balance in [Vescovi et al. (2020)](https://arxiv.org/abs/2009.05676v1), Eqs. 3–11 and Table 2, with $Q_4=26.73097$ MeV. The absolute-flux sum gives $H=1.037851$ and escaping neutrino energy $0.025007L$. We fix $k=0.024095$ approximately, holding the relative reaction mix constant in counterfactuals. We neglect smaller intermediate-nucleus and gravothermal corrections discussed in their Eqs. 24–25. The model does not assume photons observed today were generated in the core at the same time as today's neutrinos. Steady heat balance is a necessary assumption for the baseline interpretation.

The two representations in the paper do not give precisely identical central values. Their sums differ by 0.000514 in $H$. We retain both in [fusion.csv](fusion.csv) and use the published combined ratio of 1.038, its asymmetric one-sigma errors of −0.060 and +0.069, and its 99% limits of 0.888 and 1.208. No independent-flux error propagation is attempted. No raw event likelihood was refitted.

## Orbital and wind inputs

[E. V. Pitjeva, N. P. Pitjev, D. A. Pavlov and C. C. Turygin](https://arxiv.org/abs/2201.09804v1), [A&A 647, A141](https://doi.org/10.1051/0004-6361/202039893), §§3–5. [balance.py](balance.py) uses their EPM2019 fitted trend $D=10.2\pm1.4$, nominal electromagnetic loss $P=6.760\pm0.041$ and Ulysses wind estimate $W=4.8\pm1.8$. All three quoted widths are **three sigma**. Infall spans 0 to 1, conservatively including the upper endpoint. We do not use their bound on $g$ as an independent prior because it already incorporates the same solar mass budget. With their nominal $L=3.828\times10^{26}$ W and the rounded solar mass below we independently obtain $P=6.7543$.

[A. J. Finley et al. (2019)](https://arxiv.org/abs/1907.13143v1), [ApJ 883, 67](https://doi.org/10.3847/1538-4357/ab3729), Fig. 1 middle panel and Eq. 9. These are the authors' 27-day estimates from near-Earth OMNI observations with an isotropic wind approximation. Direct OMNI access returned HTTP 503 during the pilot. We use the paper's vector markers throughout. We did not reduce raw spacecraft records.

* On PDF page 3, match eight-segment filled circles about 2.8 points wide in the middle panel. Map vertical coordinates 323.021240 and 202.435181 to 0 and 3.5 trillion grams per second. Map 346.537598 and 554.769348 horizontally to 1960 and 2020. Use the plot colors for cycles 20–24.
* The mean of 688 circles is 1.44842062 trillion grams per second. The horizontal mean line gives 1.44842009. A second extraction on PDF page 5 maps ordinate 200.1060 to 1 and 124.3212 to 2 on a logarithmic scale. Exclude five legend dots. The sorted rates agree within 0.000004 trillion grams per second in each color group. Figure 2 includes gray cycle-20 points in the plot and legend despite a caption mentioning 21–24. These are two renderings of the same measurements.
* Convert with 31,557,600 seconds per year and the paper's rounded solar mass of $1.99\times10^{33}$ grams. Use equal marker weights. Times in the 1990–2008 check and overlapping 11.2-year windows are approximate. The listed standard deviations quantify variation among plotted points. They are not standard errors on an independent sample.
* The Ulysses latitude coverage and wind treatment differ from the near-Earth estimate. We neither average the estimates nor assume the discrepancy is statistical. The ±30% range on the latter is a sensitivity choice motivated by the latitude discussion in Finley §3.1. It has no confidence interpretation. Differences in sampling, plasma composition, geometry and averaging require a dedicated follow-up.

## Compatibility and sensitivity

For fixed $q$, set $H=1+q+n$. Keep it if it lies in the published 99% interval. For each wind range intersect the allowed orbital range $8.8\le D\le11.6$ with predictions as $P,W,A$ vary over their endpoints. The smallest feasible export uses low $D$, high $P$, high $W$, and zero $A$. Reverse those choices for the upper endpoint. Clip the intersection to $0\le x\le q$. This is a range check with mixed inputs, **not a joint 99% confidence interval**. The same photon normalization enters more than one quantity. We do not multiply confidence levels.

[profile.csv](profile.csv) scans $q$ in steps of 0.001 through 0.30. [check.py](check.py) independently uses linear programming to extremize $q$ and $x$ over the continuous domain. Once the nuisance rates are eliminated by monotonicity, the remaining inequalities in $q,x$ are linear. It also checks the inverse map at 96 corners and the reference false positive probability via Owen's T function. A value of “none” means there is no solution under those assumptions. The rows with $g=\pm1$ or $n=\pm0.05$ are hypothetical sensitivity tests. Without a bound on $g$, the orbital inference of $x$ is degenerate. The 25% all-export case was added to show the reach of the heat check. The baseline heat-only ceiling is $q=0.208$. A natural offset of −0.05 moves that ceiling to 0.258.

[simulate.py](simulate.py) asks a different question. Under an idealized error model, how often would both a heat excess and an apparent export be flagged? The measured heat proxy gets Gaussian noise with $\sigma_H=0.0645$, the mean of its two quoted errors. The fitted orbital rate gets independent Gaussian noise of $\sigma_D=1.4/3$. We fix $P$ and $k$ in this exercise. For the added-scatter case, include 0.6 in quadrature in the rate, motivated by one third of the Ulysses width. This represents a correctly modeled random error. The high-versus-low cases instead introduce an unrecognized fixed wind bias. The simulation uses a common pair of 250,000 standard-normal variates across scenarios, seed 122206.

Require both $\widehat H-1>1.64485\sigma_H$ and $\widehat x>1.64485\sigma_x$, with $\sigma_x^2=(\sigma_D/P)^2+k^2\sigma_H^2$. Although the input errors are independent, the same noisy heat estimate is subtracted in the orbital correction. The correlation of the two test statistics is $-k\sigma_H/\sigma_x$. Conditional integration over the heat error gives an analytic comparison for every row. The ideal no-diversion joint flag probability is 0.227%, versus 0.207% in this finite trial. A zero count does not establish zero risk. A natural imbalance of +15% deliberately reproduces the stored-energy scenario exactly. The simulation does not sample an astrophysical population.

For the narrower decision between pure storage and pure export at known $q=0.15$, $H$ is the same. The orbital means differ by $Pq$. The Gaussian 80% power target at one-sided 5% size is therefore $\sigma_D\le Pq/(1.64485+0.84162)$. This target assumes unbiased corrections. It applies only to the orbital decision with known $q$.

## Provenance and next test

The [neutrino source](https://arxiv.org/abs/2311.16226v2) is marked [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We extracted coefficients and central values and computed new ratios. Other source records carry arXiv distribution licences. We redistribute no source PDFs, plots, tables, digitized time series or third-party code. The scripts retrieve the two pinned source versions locally, check SHA-256 hashes and use numerical facts. The wind output consists of original aggregate diagnostics. All other numerical inputs and their locations are listed above.

A useful next test would calibrate the net mass flow with independent latitude coverage and a matched observing window, then lock those corrections before opening a new orbital solution. Compare simultaneous independent neutrino measurements without a luminosity prior. Post-2018 wind observations, later fits and other stars remain outside this pilot.
