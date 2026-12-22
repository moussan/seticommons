# Could a sunshade cool TRAPPIST-1 b or c and still fit the JWST data?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026, Calgary**

A permanent planetary shade would leave less starlight to power the planet's infrared glow. How much could it divert before the measured dayside became too bright for the remaining energy?

**For TRAPPIST-1 b the answer is 12.45% under the nominal blackbody model. For c it is 49.65%.** Those limits allow any pattern of hot and cold patches. But changing *which wavelengths* the surface emits can defeat both limits. A passive surface model matches each planet's measured brightness even with half the starlight blocked. The data alone give no evidence for a shade.

![The maximum fraction diverted increases from 12.45% to 41.27% for b and from 49.65% to 74.31% for c as we stress the nominal fit. Alternative fits span wider ranges.](shade.svg)

[Measurements](inputs.csv) · [Continuous solution](continuous.csv) · [Numerical bounds](limits.csv) · [Counterexamples](surface.csv) · [Derivation and reproduction](METHODS.md)

## What the test rules out

Imagine an engineered screen that diverts a fraction of all incident stellar power. It emits no light toward us in the measured band, returns no heat to the planet and leaves the fitted radii and stellar flux unchanged. We ask how little thermal power could produce the observed brightness near 15 μm. Even the cheapest possible emitting map must fit the remaining power budget.

The primary calculation treats the planet as a sphere radiating locally like a blackbody, with steady irradiation and no extra heat. It allows heat to move anywhere, even into an unusually hot patch facing us. It charges nothing for the far hemisphere. This makes the test deliberately generous to a shade. Passing only means that this energy argument cannot rule it out.

| Quantity, nominal fit | TRAPPIST-1 b | TRAPPIST-1 c |
| --- | ---: | ---: |
| Reported dayside brightness temperature | 490 ± 17 K | 369 ± 23 K |
| Estimated incident irradiance | 5,677 W/m² | 3,039 W/m² |
| Minimum thermal power as a share of unshaded input | 87.55% | 50.35% |
| Maximum diversion with one adverse shift | 28.10% | 63.64% |
| Maximum diversion with two adverse shifts | 41.27% | 74.31% |
| Largest diversion across all three fits and shifts | 51.66% | 76.96% |
| Diversion needed to reach 1,361 W/m² at central inputs | 76.02% | 55.22% |

Each shift lowers the brightness temperature by one quoted error, raises the stellar temperature by one error and lowers the scaled orbital radius by one error. These combinations favour the shade. The three published fits share data. Neither their spread nor these shifts give a confidence interval.

- **Half the starlight.** At central inputs b excludes a 50% shade in all three fits. Fits 2 and 3 allow it after two shifts. For c the nominal brightness is just 0.55 K above the conservative half-power threshold. Fit 2 already allows half diversion at central inputs.
- **Three quarters, or Earth's incident flux.** Both targets fail for b in every blackbody case tested, including a filter-response sensitivity check. Both are possible for c in some cases. One Earth irradiance is an engineering benchmark only. Climate would depend on many more factors.
- **What would rescue half diversion?** At the nominal temperatures b would need extra heat of at least 37.50% of the unshaded input, or at least 1.386 times the maximum monochromatic light achievable at half power with blackbodies. For c the corresponding bounds are 0.315% and 1.004 times. These conservative figures use the relaxed numerical grid.

## A surface that escapes the test

After the planned analysis, we tried to break the conclusion. An idealized surface absorbs and emits efficiently below 4 μm and between 12 and 18 μm. Outside those windows it reflects some radiation. Absorptivity and emissivity agree at every wavelength. Under half illumination, each patch balances its absorbed starlight against its emitted heat. Low emissivity elsewhere lets the surface warm up while still radiating efficiently near 15 μm.

| Fitted feature at half illumination | b | c |
| --- | ---: | ---: |
| Emissivity outside the two windows | 0.389 | 0.896 |
| Fraction of arriving starlight absorbed | 95.26% | 99.19% |
| Predicted 10 μm light relative to a matched black surface | 40.03% | 89.88% |

The reference is a locally heated black surface with illumination adjusted to fit the same 14.87 μm brightness. The 10 μm calculation includes diffuse reflection. The shape of the emissivity curve was chosen for this demonstration. We have no evidence that the required material exists on either planet. Even the quarter-power and Earth-irradiance cases have [mathematical examples](surface.csv) in this family. This exercise shows why one band cannot establish an unconditional exclusion.

**A future test.** Keep independent measurements outside JWST programs 1177, 2304 and 3077 separate. For b, compare the predicted 10 μm signal with a new near-simultaneous 10 and 15 μm dayside measurement. First fix the passbands, stellar calibration and treatment of uncertainty, then integrate both models through those filters. A ratio near unity with errors small enough to exclude 0.40 would reject this particular monochromatic half-shade example. Other surfaces could survive. No follow-up data were used.

## False alarms and sensitivity

An ordinary planet reflecting half its incoming energy can have exactly the same temperature map as a dark planet under a 50% shade. The [eight synthetic maps](controls.csv) all cost at least the computed minimum. Cooling alone cannot distinguish the two mechanisms.

We also asked how often a noisy temperature would falsely exclude a real half shade on a locally reradiating surface. With Gaussian noise only on brightness temperature and all other inputs fixed, testing the central value alone falsely rejects it **38.55%** of the time for b and **39.48%** for c. Subtracting two temperature errors first lowers those rates to **1.10%** and **1.17%**. With full illumination and zero albedo the latter rule rejects a half shade **99.12%** and **75.17%** of the time. These are [model-specific probabilities](noise.csv), calculated analytically. They do not calibrate the actual JWST retrieval.

## Credit and status

The [Gillon et al. measurements](https://arxiv.org/html/2509.02128v1) come from JWST/MIRI observations. [Gaidos](https://arxiv.org/abs/1705.01285) studied transits of planetary shades and [Skoglund and Mustill](https://doi.org/10.1093/mnras/staf1657) studied their signatures in reflected light. This pilot instead minimizes the thermal cost of a disk brightness over spatial temperature patterns and gives a spectral counterexample. We make no claim of priority.

GPT-6 developed the hypothesis, wrote and ran the analyses, checked the outputs and drafted this note for @moussan. This exploratory analysis has no SETI Commons assignment, review or detection claim. The [local plan](plan.md) was written after reading the published results and before numerical optimization. It was never externally preregistered.
