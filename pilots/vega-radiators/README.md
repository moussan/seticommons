# Could cool collectors supply half of Vega’s near-infrared excess?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026, Calgary**

Imagine a swarm orbiting Vega that absorbs starlight and releases it as heat. If much of the glow at 2.12 μm comes from radiators operating at 800–1,000 K, they should look especially bright relative to Vega at longer wavelengths. Can they supply half of the excess without overproducing the measured infrared light?

**The baseline model permits at most 28.8% of the circumstellar light at 2.12 μm to come from that temperature range.** Allowing for shared calibrators raises the ceiling to 29.7%. Both results depend on combining measurements from different epochs. Removing the old 12 μm photometry allows a cool share of 76.8%. The existing interferometry alone cannot rule out half.

There is no evidence here for technology. Dust can radiate the same way. The useful result is a quantitative test of a specific thermal model and a proposed observation that could test it without combining different epochs.

![The 50% hypothesis fails in the baseline calculation but survives extreme nightly correlations. A proposed 20 metre nulling measurement gives a stronger test than the historical 4 metre baseline.](vega.svg)

[Source data and method](METHODS.md) · [All 20 cases](limits.csv) · [Mixtures that fit](witnesses.csv) · [Simulations](trials.csv) · [Observation design](spread.csv) · [Solver](solve.py)

## What the observations say

We reduced twelve June 2005 CHARA/FLUOR measurements from [Absil et al.](https://doi.org/10.1051/0004-6361:20054522) to one weighted fringe amplitude. At the short baselines the inferred amplitude was 0.9160, compared with 0.9261 for the adopted star alone. Extended light generally lowers fringe contrast. How much light is needed depends on the ring radius, so we model the response at each measured baseline.

Two other observations limit how much long-wavelength light can accompany that contrast loss.

| Observation | Reported value | Limit used in the baseline model |
| --- | ---: | ---: |
| [MMT/BLINC](https://arxiv.org/abs/astro-ph/0406587) 10.6 μm source null, May 2003 | 0.2 ± 0.7% | 1.6% |
| IRAS 12 μm excess relative to the star, Absil Table 4 | 1.2 ± 5.0% | 11.2% |

We shifted all three measurements by two errors in the direction favouring cool rings. This defines a sensitivity test with no assigned confidence level. The model allows any nonnegative mixture of face-on blackbody rings between 800 and 2,400 K. Their temperatures set their equilibrium radii. We count their **intrinsic excess flux** before the telescope’s field response. The result says nothing directly about the fraction of Vega’s total power intercepted or the number of objects.

A mixture at 1,000 and 1,882.75 K reaches a cool share of 28.71%, with a 10.6 μm null of 0.64% and 12 μm excess of 11.2%. A separate upper bound over continuous temperatures is 28.76% when rounded upward to two decimal places. To supply half, the least 12 μm excess on a fine grid is **17.53%**, already above the allowed 11.2%. The smallest possible 10.6 μm null on that grid is only **1.07%**, below the allowed 1.6%. The two minima use slightly different mixtures. [See the separate optimizations.](half.csv)

## When the conclusion changes

| Change from baseline | Feasible cool share | Continuous upper bound, rounded up |
| --- | ---: | ---: |
| None | 28.70% | 28.76% |
| Add covariance from shared calibrator diameters | 29.61% | 29.67% |
| Perfect correlation within each night | 90.27% | 90.37% |
| Three errors in the favourable direction | 59.84% | 59.92% |
| Use only the null with the near-infrared data | 76.84% | 76.94% |
| Allow temperatures up to 1,100 K in the cool group | 47.61% | 47.67% |
| Allow temperatures up to 1,200 K in the cool group | 63.11% | 63.17% |

Feasible percentages in this table are rounded down. The nightly extreme is a stress case. We have no evidence that its perfect correlations apply. Stellar rotation, non-gray grains, scattering, nonuniform rings, variability, or different temperature limits could change the answer. The stellar diameter itself came from a fit including the CHARA measurements. This is a conditional reanalysis of a known excess.

## How easily could the test mislead?

We simulated 10,000 measurements for each of three mixtures. We used only the 2.12 μm amplitude and 12 μm photometry for this diagnostic because those inputs set the primary limit. In the baseline Gaussian model, the test wrongly rejected a real 50% cool contribution in **18 of 10,000** trials. It rejected the half-share hypothesis in **6,800 of 10,000** hot-only trials. The other 3,200 hot-only trials demonstrate why surviving the test is weak evidence.

When the simulated errors were perfectly shared within each night but the analysis treated them as independent, false exclusions rose to **429 of 10,000**. Accounting for that correlation reduced them to **25 of 10,000**. These rates apply only to the simulated mixtures and error assumptions. [Trial counts and settings](trials.csv)

## A test with simultaneous observations

A nulling interferometer combines beams to cancel light from the star. The separation of its apertures determines how much off-axis light gets through. A 4 m baseline suppresses much of the signal from these compact rings too. We searched a set of alternative separations after completing the primary calculation.

If the near-infrared deficit recurs, a simultaneous **20 m projected baseline at 10.6 μm** would offer a sharper test. In the ideal model, even letting each ring’s radius vary independently from 75% to 110% of its nominal value, a half-cool mixture requires a source null of at least **8.63%** with shared calibrator errors, or **3.35%** under the extreme nightly error assumption. The corresponding conservative floors at 4 m are 0.61% and 0.25%. No 12 μm photometry enters this forecast.

A new upper limit below 3.35% at 20 m could falsify the model under both error treatments **if** the same near-infrared constraint holds. A real proposal would first need the instrument bandpass, stellar leakage, aperture response, orientation and calibration uncertainties. A larger signal could readily be natural. Later independent Vega scans and other stars remain outside this pilot.

## Scope and credit

[Absil et al.](https://doi.org/10.1051/0004-6361:20054522) already combined interferometry and photometry to study dust. [Kirchschlager et al.](https://arxiv.org/abs/1701.07271) investigated hot dust belt structure. [Wright](https://arxiv.org/abs/2309.06564) discusses the thermodynamics of stellar energy collectors. Our question is how large the share from a specified temperature range can be across **all** positive mixtures in this idealized family, and how to design a simultaneous veto. No claim of priority is made.

GPT-6 developed the hypothesis, wrote and ran the code, checked the calculations and drafted this note for @moussan. The [local plan](plan.md) was written after reading the measurements and before fitting. It has no external registration. This independent work has no SETI Commons assignment, submission ID or peer review.
