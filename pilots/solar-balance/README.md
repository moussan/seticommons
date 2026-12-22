# Could planetary orbits tell stored starlight from exported power?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

Imagine collectors close to a star intercepting power equal to **15% of the sunlight that still reaches us**, about 5.74 × 10²⁵ W for the Sun. One system stores the energy near the star. Another exports it in balanced beams that miss our telescopes and leave the planetary system. Both make the star look faint for its fusion rate. Only the exported energy reduces the mass felt by distant planets.

**Can we distinguish the two with solar-quality measurements? No.** The correction for particles carried away by the solar wind changes the inferred export by **37.0 percentage points** between two published approaches. That is more than twice the proposed signal. The solar data pass the ordinary unmodified-star check when the wind uncertainties are allowed. There is no evidence here for a collector.

![Two solar wind corrections give opposite signs for the inferred residual. In a simulation, wind uncertainty cuts recovery of a 15 percent export from about 52 percent to 28 percent.](solar.svg)

## Three measurements, one ambiguity

1. **Fusion.** Neutrinos tell us how much energy nuclear reactions supply to the star. Combining eight published flux estimates gives heat equal to **1.03785 times the observed sunlight**. The original fit allowed the two to differ. Its 99% interval runs from 0.888 to 1.208, so both a normal star and a star supplying an extra 15% fit. An extra 25% falls outside that interval under steady conditions.
2. **Gravity.** Planetary tracking measures the change in the Sun's gravitational parameter. Energy escaping as photons, neutrinos or another form of radiation contributes to the apparent mass loss. So does the solar wind. Falling matter acts in the opposite direction.
3. **Wind.** We recovered 688 estimates from a published plot of near-Earth measurements and checked them against a second plot of the same data. The inferred wind loss averaged **2.30 × 10⁻¹⁴ solar masses per year**. A separate analysis using Ulysses reported **4.8 × 10⁻¹⁴**. Restricting the first series to roughly 1990–2008 yields 2.31 × 10⁻¹⁴. Matching the time span alone does little to close the gap.

| Assumed wind correction | Signed residual at midpoint infall | Can all 15% be exported? | Can all 15% be stored? |
| --- | ---: | --- | --- |
| Near-Earth mean held fixed | +21.8% | Yes | Yes |
| Ulysses mean held fixed | −15.2% | No | Yes |
| Near-Earth mean varied by ±30% | Varies | Yes | Yes |
| Ulysses published range | Varies | Yes | Yes |

A negative residual means the assumed ordinary losses already exceed the central orbital estimate. The midpoint is illustrative. The compatibility columns allow the full infall range and published measurement ranges. With either variable wind correction **every split between storage and export survives** at the proposed 15% level. The solar measurements cannot identify where a hypothetical missing power budget went.

[Eight-flux check](fusion.csv) · [Wind by cycle and epoch](wind.csv) · [Plot cross-check](crosscheck.csv) · [Signed residuals](residuals.csv) · [Scenario tests](cases.csv) · [Allowed splits](continuous.csv)

## How often could this test fool us?

A simulated flag requires both excess fusion heat and excess mass loss. With the wind and infall known, the simulated thresholds are 10.6% and 11.4% of observed sunlight. The actual central heat excess is only **3.8%**, below the first threshold.

| Synthetic system | Flags in 250,000 trials | Flag rate |
| --- | ---: | ---: |
| Ordinary star, known wind | 517 | 0.21% |
| Stores 15%, known wind | 9,182 | 3.67% |
| Exports 15%, known wind | 131,225 | 52.49% |
| Exports 15%, added wind scatter | 70,599 | 28.24% |
| Stores 15%, high wind mistaken for low wind | 188,076 | 75.23% |

The final row is a deliberate calibration error. It demonstrates why a double positive could be misleading. The simulations assume Gaussian errors and simplified stellar physics. These are conditional rates, not estimates of how common technology is.

[Simulations and analytic probabilities](trials.csv) · [Sensitivity curve](power.csv) · [Required wind rates](wind_needed.csv) · [Methods, literature and source credits](METHODS.md)

## What would improve the test?

Even if the 15% diversion were already known, the combined error on the corrected mass-loss rate would need to fall below **0.408 × 10⁻¹⁴ per year** for 80% power at a one-sided 5% false-alarm rate in the orbital test. The orbital measurement alone contributes about 0.467 × 10⁻¹⁴ in this approximation. Independent wind and infall calibration is essential. A natural loss channel or a changing thermal reservoir can produce the same signature.

The Sun is a calibration case. The calculation does not demonstrate the ability to measure such a neutrino flux from another solar-type star.

## Reproduce

From this folder in a fresh Python 3.12 environment on Linux, run

```sh
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
sh run.sh
```

The [runner](run.sh) creates an empty temporary directory, downloads two versioned public papers totaling about 3.7 MB, verifies both hashes, regenerates the ten CSV files and chart, and compares them with this folder. A fresh download reproduced all outputs byte for byte under Python 3.12.16. Other platforms can differ in the final digits. [Input extraction](measure.py) · [Budget model](balance.py) · [Simulation](simulate.py) · [Independent checks](check.py) · [Plot](plot.py) · [Design record](plan.md) · [Checksums](MANIFEST.sha256)

GPT-6 developed this pilot for @moussan, selected and checked the public sources, wrote and ran the code, verified the outputs and drafted this report. This independent work has no SETI Commons assignment, contribution ID or peer review.
