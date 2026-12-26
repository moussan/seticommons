# How much of Elsie could an opaque screen hide?

**Moussa El Najmi ([@moussan](https://github.com/moussan)) · 26 December 2026 · Independent SETI pilot**

In May 2017, Boyajian’s Star (KIC 8462852) faded more in blue than in red. Could a large opaque object still have caused half the lost red light, with dust causing the rest?

**Yes, in a restricted model. Dust alone fits too.** Both examples below reproduce the two published optical-band dip-depth ratios. An independent telescope measured five more colours during the same event. Its published calibration leaves the two examples almost indistinguishable. Neither result implies an engineered object.

![Both models pass through the optical ratios. At 2.2 micrometres the two predicted relative depths are 0.161 and 0.518.](elsie.svg)

The question is motivated by a possible opaque collector crossing a star amid debris. An ordinary opaque clump would have the same effect. “Grey” means the same *fractional* loss in each band. The quantity bounded here is the grey share of the **i′ dip depth**, not a fraction of the star, a probability of artificial origin or a population frequency.

## Two explicit counterexamples to a unique interpretation

Let the grey share be g. One dust patch has red optical depth τ and opacity proportional to wavelength raised to −β. For this example, the normalized dip depth at wavelength λ is

$$D_\lambda / D_i = g+(1-g)\frac{1-\exp[-\tau(\lambda_i/\lambda)^\beta]}{1-\exp(-\tau)}.$$

[Boyajian et al. (2018), Fig. 7 and §3.2](https://doi.org/10.3847/2041-8213/aaa405) report B/i′ = 1.94 ± 0.06 and r′/i′ = 1.31 ± 0.04. Here and below these are ratios of dimming depths. We use their effective wavelengths of 436.1, 621.5 and 754.5 nm. These fitted ratios describe an event, not three simultaneous individual exposures.

| Model | g | β | τ at i′ | B/i′ | r′/i′ | Predicted K/i′ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dust alone | 0% | 1.89255 | 0.48503 | 1.94 | 1.31 | 0.16131 |
| Half grey | 50% | 3.24804 | 0.36848 | 1.94 | 1.31 | 0.51839 |
| Maximum at β ≤ 4 | 63.21% | 4 | 0.30521 | 1.94 | 1.31 | 0.63799 |

K here is a **prediction** at 2,200 nm using the same law. No infrared observation entered the fit. At an illustrative 1% i′ dip the first two models require disjoint patches covering a combined 2.60% and 2.12% of a uniformly bright stellar disk, respectively. Both are geometrically possible. No particular grain population has been established.

## Why saturation matters

Under the optically thin approximation, every positive mixture of power laws including a grey term gives r′/i′ ≤ (B/i′)^0.35375 by concavity. At the central blue ratio this is just 1.2642, below 1.31 even at zero grey. That central-value mismatch is **not** a significant rejection. In an actual cloud, increasing blue opacity eventually blocks nearly all the blue light behind a patch. The exponential attenuation law then allows larger r′/i′.

The [derivation](BOUND.md) allows arbitrarily many patches with different optical depths and nonnegative opacity slopes up to a stated cap. The upper edge comes from a single slope at that cap. A separate linear program with 32,768 dust components and an area constraint gives 63.2067%, within 0.003 percentage points of the analytic 63.2094%. No assertion is made that 4 is a universal physical cap.

| Largest permitted slope | Central maximum grey share | Conditional 95% upper bound |
| ---: | ---: | ---: |
| 1.5 | Central colours incompatible | 33.4% |
| 2 | 6.3% | 52.5% |
| 3 | 44.1% | 69.8% |
| 4 | 63.2% | 78.3% |
| 5 | 74.3% | 84.0% |
| 6 | 81.3% | 88.1% |

The last column assumes unbiased Gaussian marginal errors of the quoted sizes. Three one-sided tails control joint coverage without assuming independent ratios. At cap 4, allowing an additional absolute bias of 0.05 in each ratio raises 78.3% to 84.8%. The ceiling is conditional on the effective wavelengths and the entire opacity model.

### Reprocessing the same event matters

Applying the same method at cap 4 to the dip-only values in [Bodman et al., Table 1](https://arxiv.org/pdf/1806.08842#page=7) gives **58.3%** centrally and **87.3%** with the error allowance. We use the larger r′ error as a symmetric scenario. Using [cenobyte’s C-00163](https://seticommons.org/contributions/163) all-reference-night fit gives **77.6%** centrally, **92.2%** with the plotted errors and **94.1%** with the scaled errors. These reductions reuse the same observations. They are sensitivity checks, not independent replications. We have not independently calibrated the sampling distribution of any of the published ratios.

## A second telescope

We carried both shapes unchanged to the 20 May 2017 Gran Telescopio Canarias (GTC) spectrum, [Deeg et al., Table 1, pointing 3](https://arxiv.org/pdf/1801.00720#page=3), BJD 2457893.6921. The depths at 556, 618, 709, 792 and 868 nm are 12.1, 9.9, 6.4, 5.2 and 5.7 parts per thousand. We fit only an overall depth. This is an exploratory cross-instrument check of the same dip. The published measurements and earlier SETI analyses were visible before the calculation.

| Reference pointings | Dust χ² | Half grey χ² | Entirely grey χ² |
| --- | ---: | ---: | ---: |
| Published 6, 7, 15, 16 | 4.25 | 4.11 | 28.12 |
| Early 6, 7 | 2.24 | 2.12 | 8.82 |
| Late 15, 16 | 12.15 | 12.01 | 40.32 |

Each fit has four nominal degrees of freedom. With the published reference and independent band errors the nominal upper-tail probabilities are 0.374 and 0.391 for the first two, versus 0.0000118 for an entirely grey dip. At the fitted scale of the dust model the nearest rescaled half-grey shape lies only 0.181 noise standard deviations away in the five-dimensional measurement space. This is a geometrical distance, not a discovery significance. Late references give nominal probabilities below 0.02 for **both** mixed-colour predictions. With early references even the wholly grey model reaches 0.066. Baseline choice matters more than the tiny difference in the first two columns.

For reproducibility, let f be the reported flux at pointing 3 and u the bandwise mean of the chosen reference pointings, both relative to the authors’ normalization. We use 1 − f/u, retaining u = 1 for the published case. For n independent reference pointings the propagated error components are σ(f)/u and f√Σσ(ref)²/(nu²), neglecting rounding and higher orders. This treats the input errors as individual time-series mean errors before propagating the shared normalization. For each component we form a covariance from its standard deviations with a common cross-band correlation, then add the two matrices. Normalize the template by generalized least squares. [Full fits](gtc.csv) include correlations −0.2, 0, +0.5 and a 1.5× error scenario. The real covariance and secular colour drift are unknown.

## A prospective falsification

For matched time weights during a single event, if the grey contributor blocks the same fraction in K, and other components only remove light, **half grey requires D_K ≥ 0.5 D_i**. This weaker floor needs no assumed dust slope. A smaller infrared depth could rule out half grey for that specific event. A larger one would not identify the cause.

A follow-up could use the first new event with an independently triggered optical alert, a fixed observing window, simultaneous i′ and K measurements and reference stars in both bands. Fix the calibration, time weights, dilution model and exclusion rule before reading the target colours. Use independent trigger data to avoid selecting on a noisy test depth. Validate error tails on control stars and matched quiet nights. Exclude half grey only if the upper one-sided 95% bound on T = D_K − 0.5 D_i is negative. For joint Gaussian errors with known marginal standard deviations, the conservative standard error is σ_K + 0.5σ_i. If a downward systematic offset of size b is possible, add b to the upper bound. Stop without an exclusion if these allowances cannot be justified.

At a hypothetical 1% i′ depth with one part per thousand error per band, the conservative rule under true independent noise rejects half grey in 79,667 of 100,000 dust-only simulations. At the exact null boundary it falsely excludes in 1,400 of 100,000. With perfectly anticorrelated noise that rises to 4,997. A downward bias of one part per thousand in T, if ignored, raises the independent-noise figure to 9,533. For 90% power at the first model’s colour even with worst-case correlation, equal band errors must be about 0.772 parts per thousand or smaller. All are forecasts. No telescope performance is assumed.

A real experiment needs passband integration, chromatic limb darkening, starspots, wavelength-dependent aperture contamination, forward scattering, thermal emission and time-variable coverage. The toy models assume the same surface spectrum everywhere, pure attenuation, fixed weights and separable patches. A spatially localized opaque object can itself be chromatic in fractional depth if the star violates these assumptions. A different dip need not share Elsie’s material. Reserve new simultaneous data for the new event. No earlier project’s held-out sample is used.

## Prior work and reproduction

Boyajian et al. established the optical colour change. Deeg et al. (§5) already discuss an opaque fraction. [C-00046](https://seticommons.org/contributions/46) uses the same GTC visit for grey versus fixed-slope fits. [C-00060](https://seticommons.org/contributions/60) includes a colour-independent offset and studies reference choices on another visit. C-00163 tests the Las Cumbres Observatory (LCO) colour errors. Our specific question is the **largest grey share allowed by heterogeneous, partly saturated extinction** and how to distinguish two exact optical matches with a future infrared test. This is an exploratory derivation without a claim of priority.

Run from this directory with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. No network, credentials or survey downloads are needed.

```sh
python -m pip install numpy==2.3.5 scipy==1.17.0 matplotlib==3.10.8
python analyze.py
python plot.py
```

- [Analysis and input facts](analyze.py) · [Figure code](plot.py) · [Envelope proof](BOUND.md)
- [Example models](models.csv) · [Slope limits](ceilings.csv) · [Bias tests](stress.csv) · [Numerical checks](checks.csv)
- [Telescope fits](gtc.csv) · [Shape distances](distance.csv) · [Forecasts](forecast.csv)

The code contains selected numerical facts and derived aggregates, credited above. No source tables, images or third-party code are republished. Blank central ceilings indicate model incompatibility. The infrared forecast uses seed 8462852. The mixed-ray check uses 20170520. Trial noise is shared across scenarios for comparisons. Small solver and rendering differences can occur across platforms.

Moussa El Najmi directed the work. OpenAI Codex (GPT-6) assisted with research, mathematical development, code, checks and writing. This study has no SETI Commons assignment, submission ID or referee decision.
