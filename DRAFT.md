# Which measurements help test a 10% stellar-engine population?

**Retrospective forecast · J2 reporting revision, 28 December 2026**

In a model of 300 selected stars, radial velocities alone first reached 90% power on both tests at 55 years, compared with 75 years for a half split and 120 for positions alone. One test rejects zero hosts when 10% host engines. The other rejects the 10% model when there are no hosts. Both target 5% error under the model being tested. The comparison assumes extremely precise measurements, external calibration and a particular distribution of ordinary companions.

**These times are simulation results.** They are the first points on a tested grid under one rule. We have no demonstration that the necessary precision, calibration or companion rejection can be achieved, and no measurements establishing an engine population or limiting its prevalence.

## What is compared

The same 300 selected stars each receive 50 new slots per year. One slot buys either one velocity at 1 mm/s precision or one two-coordinate position at 1 µas precision per axis. The split spends half the budget on each. A second calculation charges four slots per sky visit. External reference and companion observations are assumed available to every design. Their cost and feasibility are unknown.

Each star independently has a 10% chance of hosting an engine in the alternative scenario. The realized number can differ from 30. The specified hosts have a persistent isotropic thrust at half the individual photon-momentum ceiling, the ideal hemisphere in [Forgan §2, equation 1](https://arxiv.org/pdf/1306.1672). Stellar power per unit mass is estimated from absolute V magnitude assuming a common bolometric correction. A perfect directed photon outflow at fixed escaping power L cannot exceed L/c in force. The hemispherical model is optimistic, and neither its efficiency nor the underlying luminosity is measured for a real engine.

The simulated survey includes perspective and Galactic errors shared across measurements, common calibration errors across stars, independent residuals, missed circular companions and losses from companion rejection. It keeps about 201 stars at 30 years, 221 at 100 and 226 at 150, always starting with and paying for 300. No observed slope or flag was used to choose the 300.

## Two tests and a count difference

* **Detection power** is the chance a high flag count rejects the specified zero-engine model if 10% of stars host engines. Mistaking foregrounds for a population is its false positive.
* **Exclusion power** is the chance a low flag count rejects the specified 10% model if nobody hosts an engine. Wrongly rejecting that 10% model is its Type I error.
* **Excess flags** are the difference in the two mean counts. An excess of nine means nine additional flags on average across the 300. It is not a detection probability.

I targeted 5% survey Type I error separately for both tests, using one simulated sample for calibration and another for evaluation. Each has 32,768 universes in the base design. Because the count is discrete, the calibrated rule randomizes at one boundary. Each reported trial probability averages over that randomization. For a companion-free star the primary per-star Gaussian tail is 0.006334% in every dimension. The foreground mixture remains in the survey calibration.

For example, at 100 years the split yields a 2.76% false-positive rate if detection requires at least six flags, versus 7.67% at five. The calibrated policy rejects at six or more, and with probability 42.72% at exactly five. In independent validation it reaches 4.86% [4.60%, 5.15%]. This statistical comparison does not propose randomizing decisions about individual targets.

**The two tests do not classify a survey into one of two populations.** For the 150-year split under the primary rule, the high-count test always rejects zero above five flags. The low-count test always rejects 10% below eleven flags. Counts of six through ten therefore reject both models, regardless of boundary randomization. The population could lie between the two assumptions, or the companion or calibration model could be wrong. For the 30-year split, two through four flags reject neither. Estimating a prevalence interval would require actual observations and a validated family of tests across possible fractions.

### First tested duration with at least 90% power

Values are years. Pairs are **detection / exclusion**. J1 used a low-count rule only, with norm four in all dimensions and at most four flags for single channels or five jointly. The final column shows the effect of replacing the Gaussian screen by an independently trained per-star screen that includes companion leakage and admits 1.5% of retained simulated nulls.

| Design | Original J1 rule, exclusion | J2 primary | J2 primary without boundary randomization, strict | J2 full-null screen |
|---|---:|---:|---:|---:|
| Radial | 60 | 55 / 55 | 60 / 60 | 50 / 50 |
| Half split | 75 | 75 / 75 | 80 / 80 | 60 / 60 |
| Sky | 115 | 120 / 120 | 120 / 120 | 105 / 105 |
| Half split, sky costs 4× | 75* | 80 / 80 | 90 / 80 | 60 / 60 |
| Sky, sky costs 4× | 150* | 155 / 155 | 160 / 160 | 135 / 140 |

*The last two old-rule durations apply J1's rule retrospectively in J2. The 4× split at 75 years is borderline (rejection under .10 about .0496). These are grid crossings, not continuous minima. The full-null comparison is exploratory and changes both the tail level and the treatment of foregrounds. It assumes their distribution is known.*

At the primary crossings, detection and exclusion powers with pointwise 95% simulation intervals are

| Strategy | Detection | Exclusion | Allocated slots before losses |
|---|---:|---:|---:|
| Radial, 55 yr | .915 [.911, .918] | .913 [.906, .921] | 825,000 |
| Split, 75 yr | .911 [.907, .915] | .914 [.906, .924] | 1,125,000 |
| Sky, 120 yr | .937 [.933, .940] | .941 [.938, .944] | 1,800,000 |
| Split 4×, 80 yr | .921 [.918, .925] | .928 [.924, .931] | 1,200,000 |
| Sky 4×, 155 yr | .930 [.925, .935] | .922 [.916, .928] | 2,325,000 |

At four slots per sky visit, rounding down can leave up to three slots per star unused. The preceding 4× split detection point at 75 years gives .8999 [.8955, .9041]. The full-null sky 4× point at 135 gives .9022 [.8968, .9081]. Both straddle .90. Intervals describe simulation uncertainty conditional on inputs and rank thresholds. The grid was not corrected for simultaneous selection.

Across this simulation’s primary grid, held-out survey error rates range from 4.69% to 5.03% for detection and 4.81% to 5.27% for exclusion. The nominal 5% is a calibration target. A conservative empirical-CDF margin reduces the target to 4.32%. Validation rates then stay below 4.62%, and the first exclusion passes shift to 60, 80, 120, 80 and 155 years in table order. For the full-null screen the aggregate per-star rates among survivors run from 1.494% to 1.516% and survey errors from 4.64% to 5.24%.

### Which secondary timings are unstable?

The table preserves the original estimates. Three secondary cases moved by one grid step in a separate private check using new draws. For the legacy fourfold-cost split, .0496 at 75 years is just below .05. For sky-only at fourfold cost under the old norm but the new randomized count calibration, detection power at 145 years is .8984 [.8942, .9032]. For the standard split under the conservative calibration margin it is .9027 [.8989, .9063] at 75 years. None is a secure tie-breaker. The calculations and tables here use only J2’s own draws.

A whole-count rule can jump when its estimated boundary moves by one flag. At 80 years for the fourfold-cost split, the validation probability of four or fewer flags under 10% occupancy is .04895. Using four rather than three as the maximum count for exclusion changes power from about .814 to .926. A boundary rule that admits a fraction of tied counts changes more smoothly. Intervals for secondary crossings are pointwise, conditional on the particular trained screen. The nominal error target is not a guarantee for a selected strategy or a different physical model.

## Does the split actually help?

The primary simulation below uses equal slots across strategies at each duration. Each cell gives **excess flags / detection power / exclusion power**. A value shown near one is a simulation estimate.

| Years | Radial | Split | Sky | Split 4× | Sky 4× |
|---|---|---|---|---|---|
| 30 | 2.52 / .426 / .354 | 0.94 / .158 / .124 | ≈0 / .048 / .050 | 0.94 / .157 / .124 | ≈0 / .049 / .050 |
| 100 | 9.05 / .981 / .987 | 9.01 / .979 / .986 | 3.26 / .564 / .470 | 7.97 / .960 / .967 | 0.47 / .097 / .081 |
| 150 | 9.69 / .988 / .995 | 14.62 / .9998 / .99997 | 12.63 / .9984 / .9998 | 10.98 / .9945 / .9985 | 5.90 / .883 / .867 |

The replay regenerates the 100-year comparison chart in replay/comparison.svg.

At 30 years the split loses 26.82 [26.30, 27.33] percentage points of detection power relative to velocities alone. Sky positions must reveal curvature, which is especially difficult on a short baseline.

**At 100 years the sign depends on which residuals count as unusual.** A velocity provides one component. The combined score has three, so noise alone exceeds the old cutoff about 18 times as often in the split. J1’s apparent 21% increase in excess flags largely reflected that difference. Equalizing the Gaussian tail still leaves missed companions. In the primary simulation they help bring the zero-host flag rates among retained stars to about 0.978% radial, 1.022% split and 0.969% sky, far above the 0.006334% Gaussian tail.

| Per-star rule at 100 years | Split minus radial detection power in percentage points, 95% simulation interval |
|---|---:|
| Same old numerical cutoff, recalibrated survey decision | +1.30 [+1.17, +1.42] |
| Primary matched Gaussian tail | −0.13 [−0.25, −0.02] |
| Looser matched Gaussian tail | +0.28 [+0.19, +0.37] |
| Independent full-null training | +1.00 [+0.87, +1.14] |

The last comparison changes both the tail probability and the handling of companions. It cannot isolate an effect of adding orbits. Under the primary rule, charging four slots per position reduces the split’s relative power to −2.05 percentage points.

**At 150 years, under the optimistic primary assumptions**, the split gains 4.92±0.013 flags (one Monte Carlo SE) and 1.20 [1.08, 1.33] percentage points in detection power. At fourfold sky cost it gains 1.28±0.008 flags and 0.68 [0.58, 0.77] percentage points. The radial design already has 98.8% detection power. More flags therefore translate to a modest power gain. Finite simulations cannot establish perfect power.

## Calibration is decisive

The optimistic model assumes an external distance error of 0.002%, a motion error of 0.0002 mas/yr per axis, absolute velocity uncertainty 0.3 m/s, a 1% Galactic tensor error, and local and common calibration terms of 1.5×10⁻¹⁴ m/s² per mode. The median catalogue distance and motion errors exceed the local targets by factors of about 32, 175 and 155. In these stress tests the split gives the following 100-year results.

| Actual case | Detection false positives | Detection power | Exclusion power |
|---|---:|---:|---:|
| Base | .049 | .979 | .986 |
| Shared calibration SD ×3, recalibrated | .049 | .906 | .906 |
| Same error, calibrated as base | .097 | .984 | .946 |
| Miss 10% of companions instead of 2% | .044 | .751 | .732 |
| Catalogue distance and motion errors | .046 | .117 | .093 |
| Several residual budgets relaxed together | .049 | .553 | .451 |

The wrong-calibration false-positive rate has a 95% simulation interval of .092–.103. Its apparent high power is misleading. At 150 years and tripled shared calibration uncertainty properly modeled, split detection and exclusion powers still reach .996 and .999. With the broader mixed stress they reach only .863 and .840. Using the catalogue errors plus broader stresses and missed companions gives .074 and .074. These cases change the forecast without changing the amount of observing time.

The catalogue-error stress used the reported parallax and correlated proper-motion errors in the perspective correction. It covered only the three equal-cost strategies, only 30, 100 and 150 years, and only the tight per-star screen. At 150 years the nominal detection / exclusion powers were .097 / .073 radial, .426 / .320 split and .488 / .401 sky. None reached 90%. This statement does not extend to higher sky costs, untested times or other statistics.

## What the real data establish

The reviewed same-author [C-00479](https://seticommons.org/contributions/479) and [C-00480](https://seticommons.org/contributions/480) inputs yield 6,120 quality overlaps and 1,645 eligible stars. I retained the nearest 300, at 5.01–31.76 pc. These selected velocity standards include 16 GCS binary flags. Actual Soubiran dates provide 9,924 group-day minima and a median span of 12.18 years. Hipparcos–Gaia gives component response times of 11.95–13.10 years. Even the full photon ceiling with 10% occupancy changes any test probability in the assumed joint Gaussian summaries by at most .000930. This is a sensitivity bound, with no claim that any measured residual was zero.

A separate ambiguity remains even at future precision. In an enlarged model, undetected circular companions of 0.28–3.52 Earth masses at about 193–227 au can imitate the midpoint accelerations of the proposed hosts. With no ancillary discrimination the full projected time series at the original 60-year radial, 75-year split and 115-year sky settings has probability-difference upper bounds of approximately .3713, .4603 and .2468 for these competing populations. The tests seek .85 separation. The construction imposes a tuned population outside the forecast prior and makes no claim about its frequency. A permanent independent floor of 10⁻¹¹ m/s² per axis separately limits that difference for the engine versus zero-engine test to .133 or less at any duration.

[The reviewed HARPS forecast C-00086](https://seticommons.org/contributions/86) and [C-00472](https://seticommons.org/contributions/472) use different selection, masking and tide models. The hemispherical floor in C-00472 is not contradicted by assuming better external calibration. [C-00184](https://seticommons.org/contributions/184) is contested over slope selection and other assumptions. Its annual precision is not a visit precision. Here no large observed slopes are removed. The new comparison is conditional on the matched frame and the nuisance models. It supplies neither an observed prevalence bound nor evidence of technology.

This analysis was prepared privately before any assignment. J1 and J2 refer to versions of one study. No public registration, formal review of this study or platform approval is implied. See [methods](METHODS.md) and [reproduction instructions and attribution](README.md).
