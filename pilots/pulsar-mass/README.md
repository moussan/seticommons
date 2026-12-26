# Could a small rotating mass hide a gravitational-wave beacon at Vela?

**Moussa El Najmi ([@moussan](https://github.com/moussan)) · Independent SETI pilot 23 · 26 December 2026**

A clock locked to a pulsar could identify its frequency to a distant observer. Suppose an engineered distribution of matter rotated with the pulsar and radiated 1% of the star’s lost rotational power as continuous gravitational waves. Could it stay below published strain limits by sending most of its power at the spin frequency, where detectors are less sensitive?

**At Vela, shifting power helps only at a substantial cost in moving mass.** Within 335 km of the centre, the most favourable geometry requires at least **0.289 Earth masses** to stay inside both amplitude limits. A budget of 0.10 Earth masses fails. At the Crab, the wave limits alone disfavor every split of the proposed 1%. There is no detection.

![At Vela the upper limit permits at most 5.8 percent at twice the spin frequency, while a 0.10 Earth-mass budget needs at least 83.3 percent.](vela.svg)

The 1% power share and 0.10 Earth-mass budget are illustrative choices in an exploratory analysis. We also compute the full mass curve and invert it. No assumed probability of engineering enters the calculation.

## What the measurements say

We used two well studied young pulsars with spin-down limits and orientation information. The [LIGO–Virgo–KAGRA O4a study, Table 2](https://arxiv.org/pdf/2501.01495#page=25) gives upper limits for emission rotating in step with each star. Use the unrestricted Bayesian **dual-harmonic** columns for both amplitudes. These are published measurements of sensitivity, with no new detector strain analysis.

| Target | Spin-down strain | Limit at spin, C21 | Limit at twice spin, C22 | Largest combined power inside both limits |
| --- | ---: | ---: | ---: | ---: |
| Crab J0534+2200 | 1.43 × 10⁻²⁴ | 6.6 × 10⁻²⁶ | 5.4 × 10⁻²⁷ | 0.0190% of spin-down |
| Vela J0835−4510 | 3.41 × 10⁻²⁴ | 2.9 × 10⁻²⁴ | 4.1 × 10⁻²⁶ | 4.578% of spin-down |

The total power fraction is (C21 / (4 h_sd))² + (2 C22 / h_sd)². The factors differ because the angular radiation patterns and wave frequencies differ. For Vela at 1% of spin-down, the high tone can carry at most **5.78% of the proposed signal**. The rest must come from the low tone. The 5.78% and 4.578% figures have different denominators.

## Why the mass matters

At fixed angular speed, matter confined to the equatorial plane cannot radiate the spin-frequency quadrupole. Moving mass away from that plane makes the lower tone possible. The [derivation](BOUND.md) bounds the mass required by *any* positive spatial distribution with this rigid rotation, optimized over shape and relative phase. It includes explicit geometries attaining the instantaneous bound. Whether they can stay in place is a separate dynamical question.

We take the radius of a circular orbit matching the spin as a benchmark size, measured from the centre. This is 335.0 km for Vela at 11.19 Hz around 1.4 solar masses. At a budget of 0.10 Earth masses the model needs **at least 83.26%** of its GW luminosity at twice the spin frequency. The required C22 is at least 1.56 × 10⁻²⁵, **3.79 times** the quoted Bayesian upper limit. This conflict uses the high tone alone and does not require independent errors in the two tones.

Equivalently, inside both thresholds and at the example mass and radius, the most power this Vela model can radiate is **0.180% of spin-down**. The simpler all-high-tone geometry would need only 0.0269 Earth masses at 1% power, but its high tone would be too strong.

## What changes the answer?

| Vela scenario at 1% power | Minimum Earth masses inside both limits |
| --- | ---: |
| Reference | 0.289 |
| Earlier [2022 search, Table 4](https://arxiv.org/pdf/2111.13106#page=23) | 0.246 |
| O4a with orientation information | 0.291 |
| Both amplitude limits raised by 10% | 0.286 |
| Stellar moment of inertia halved | 0.196 |
| Allowed radius doubled | **0.072** |

**Radius can reverse the conclusion.** The nominal 0.10 Earth-mass budget would need at least 569.5 km. At twice the benchmark radius the kinematic requirement fits. Corotation there would require support, and the speed would reach 0.157 times the speed of light at the equator. These are leading-order slow-motion results. They omit relativistic corrections, stress contributions and orbital stability. A free equatorial orbit cannot realize the required low tone. The reference optimum has transverse angular momentum about 0.070% of the canonical stellar spin and would need compensation or a torque.

Half the canonical inertia, 10% greater distance, 10% higher thresholds and 2.2 solar masses taken together give 0.139 Earth masses at that star’s corotation radius. These exercises vary inputs as scenarios, without a joint astrophysical prior. The separate 2022 data provide an epoch comparison for these stars. We did not multiply posterior probabilities across epochs or pipelines. For a future test, reducing Vela’s C21 limit to 40% of its O4a value with C22 unchanged would put the entire 1% curve outside the rectangle, even without a size limit. Reserve new dual-harmonic data for that check.

## False alarms and interpretation

- The published unrestricted dual-harmonic F-statistic p-values are **0.19 for Crab and 0.65 for Vela**, both above the authors’ 0.01 detection threshold. The required Vela C22 also exceeds that pipeline’s upper limit by 3.89 times. The pipelines share observations. These p-values concern noise under the wave search, not artificial origin.
- Each Bayesian limit is a 95% marginal upper quantile. Using exact quantiles from the same fit would enclose at least 90% of its posterior by the union bound, per target. Rounding makes this nominal. Neither the rectangle nor the resulting mass floor is a 95% joint credible interval. A fixed split, a mass prior or an occurrence rate would need new inference. The [public figure release](https://dcc.ligo.org/G2402400/public) lists no paired posterior draws.
- [Jones](https://arxiv.org/abs/0909.4035) describes natural emission at both frequencies through superfluid pinning. No detection statistic here distinguishes intelligence. A beamed emitter with other angular patterns, an intermittent or drifting signal, stellar mass redistribution or coherent cancellation is outside the model.

## Provenance and reproduction

[Chennamangalam et al.](https://arxiv.org/abs/1311.4608) discussed artificial modulation of pulsar light. [Abramowicz et al.](https://arxiv.org/abs/1903.10698) proposed a continuous gravitational-wave messenger near a black hole. [The J0537 study, p. 7](https://arxiv.org/pdf/2012.12926#page=7) already discusses summing the two harmonic luminosities. Our specific test connects those luminosities to the minimum positive mass for a specified radius. We make no claim of priority.

Run from this directory in Python 3.12 with only the standard library.

```sh
python analyze.py
python check.py
python figure.py
```

- [Inputs and calculation](analyze.py) · [Limits](limits.csv) · [Power allocations](splits.csv) · [Sensitivity](sensitivity.csv)
- [Independent calculations](check.py) · [Minimum high-tone amplitudes](conflict.csv) · [Figure source](figure.py)

The scripts use selected numerical facts from the cited tables and our own calculations. They reproduce no third-party figures or code. We keep the printed spin frequencies as scale inputs, including 29.95 Hz for the Crab in O4a. This differs from 29.6 Hz in the earlier table. The Crab power comparison uses the published spin-down strain directly and is unaffected by this frequency choice. The ±2% frequency cases test only the geometric scale at fixed strain normalization. The stellar inertia reference is 10³⁸ kg m². Solar and Earth mass parameters follow [IAU B3](https://doi.org/10.3847/0004-6256/152/2/41). All CSV power shares are fractions. Empty cells mean no admissible split or no applicable comparison. An uncapped sum above one indicates a nonbinding spin-down constraint.

The checks integrate both polarization patterns, minimize the moment independently for 1,001 splits, reconstruct the attaining geometries and test 20,000 random six-point distributions with seed 112719. The largest absolute error in the dimensionless minimum was below 10⁻¹¹. The random checks test the inequality, not detector sensitivity or false alarms. No earlier held-out data were used.

Moussa El Najmi directed the research. OpenAI Codex (GPT-6) assisted with the hypothesis, derivation, literature search, software, checks and writing. This independent pilot has no SETI Commons assignment, submission ID or review.
