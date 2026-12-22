# Two gamma-ray lines that mark the electron rest energy

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026, Calgary**

Could an emitter mark the familiar 511 keV annihilation energy without transmitting directly on the bright Galactic line? We looked for a red and blue pair whose **geometric mean is 511 keV** in a published spectrum of the Galactic bulge. Such a pair could arise from two cold, oppositely moving electron–positron populations seen along their axis. The test assumes the same speed across the emitting population and equal line areas reaching the observer.

**No pair passed.** The best score was 1.52 standard errors at a speed of 2.9% of light speed. In 100,000 noise simulations, 32,703 scans produced an equally high or higher score. Even at this best speed the red side had a negative fitted area. The data give no evidence for a beacon.

![The largest of 49 paired-line scores is 1.52, below the 3.02 threshold. For a pair at 10% of central contrast, recovery falls from 49% to 22% with moderate channel correlations.](scores.svg)

[Original public measurements, Fig. 4a](https://arxiv.org/pdf/1512.00325v1#page=6) · [49 scores](scan.csv) · [Noise trials](null.csv) · [Injection tests](injections.csv) · [Code](search.py) · [Reproduction](#reproduction)

## What the spectrum can rule out

The primary trial used a speed of 2% of light speed, giving lines at **500.88 and 521.32 keV**. We express their combined area as a fraction of a local central contrast, defined below. This avoids inferring a luminosity, distance, absolute calibration or fraction of antimatter consumed.

| Test and assumptions | One-sided 95% upper endpoint |
| --- | ---: |
| Primary speed, independent channel errors | 5.90% |
| Primary speed, blue side alone with no continuum subtraction | 6.56% |
| Primary speed, neighboring error correlation 0.4, refitted | 7.97% |
| Primary speed, 3 keV observed line width | 7.65% |
| Primary speed, independent errors enlarged by 50% | 8.91% |
| Simultaneous bound across 49 speeds, baseline assumptions | 16.27% |

Under the primary assumptions a **10% pair fails at the specified 2% speed**. A 5% pair survives. Neither benchmark is excluded everywhere on the search grid. These are conditional, approximate bounds from points digitized from a published figure. The primary fit was negative (−2.43 standard errors). We kept that sign in the search and, as a post-plan precaution, prevented a downward fluctuation from creating an artificially impressive zero upper endpoint.

There is a substantial uncertainty about the channel covariance. If only the displayed marginal errors are trusted and correlations are allowed to be arbitrary, a conservative upper endpoint for the positive-weight blue-side test rises to **35.10%**. A strong exclusion then disappears. [Alternative fits](sensitivity.csv) and [fixed-filter checks](robustness.csv) show the difference between changing a fit and changing the assumed noise around it.

## What would we have missed?

We calibrated a one-sided threshold using the largest score across the 49 speeds in each simulated spectrum, then required a positive fitted amplitude on both sides at the winning speed. We tested it on a separate simulation batch. The injected lines were centered at the primary energies, with a combined area scaled to the measured central contrast.

| Injected area | Recovery with independent noise | Recovery with neighboring correlation 0.4 |
| --- | ---: | ---: |
| No injection, false alarm | 1.03% | 1.00% |
| 5% | 9.03% | 4.32% |
| 10% | 48.84% | 22.16% |
| 15% | 90.87% | 58.45% |
| 20% | 99.61% | 88.97% |

Each cell uses 20,000 trials. Rows within a noise model reuse noise draws. A pass can occur at the wrong speed. At 10% with independent noise, 8,692 of 20,000 trials passed within 0.001 of the injected speed in units of light speed. When the injected width increased from 2.2 to 3 keV and the search retained the narrower template, overall recovery dropped to 25.90%. Excluding a value in this particular spectrum and reliably finding it in new noisy spectra are different tests.

The table recalibrates the threshold for each noise model. In a separate [deliberately miscalibrated experiment](misspecification.csv), applying the independent-noise procedure to correlated noise raised the false-alarm rate to **8.46%** for correlation 0.4 and **14.19%** for 0.7. These are simulations. We have no measurement of those correlations for the original channels. Strong correlation of 0.7 gives a poor background-only fit in these windows, with χ² of 135.6 for 52 degrees of freedom.

## Data and method

[Siegert et al., A&A](https://doi.org/10.1051/0004-6361/201527510) separated the Galactic emission into sky components using INTEGRAL/SPI. We used only Figure 4a on page 6 in [arXiv version 1](https://arxiv.org/abs/1512.00325v1). The bulge spectrum is already a fitted spatial component. It cannot set a general limit on an isolated point source, short transient or emission absorbed by the original instrumental background model.

1. [Read the plotted points](spectrum.py). The program checks the PDF digest, axes and all 80 cross centers and half-heights. It checks horizontal markers against vertical midpoints and duplicate center marks. We take the half-heights as one-standard-error estimates. No event records, article pages, author figures or original data tables are redistributed.
2. Define the reference contrast $R$ as the sum of bin heights from 507 to 515 keV minus twice the sum in 505–507 and 515–517 keV. All bins are 0.5 keV wide, so the common bin-width factor cancels. This linear contrast removes constant and linear backgrounds in the central window. A curved continuum and genuine line wings can enter it. It differs from the original paper’s fitted annihilation flux.
3. Use $b=v/c$, $d=\sqrt{(1+b)/(1-b)}$ and line centers $511/d$ and $511d$ keV. We use 511 as a rounded reference. Integrate the two Gaussians across each energy bin with total area one before window selection. The assumed 2.2 keV full width at half maximum is an effective observed width. The paper reports about 2.2 keV instrument resolution at 662 keV. We do not claim that a Gaussian exactly describes the response at 511 keV. We also vary width, common offset and received area ratio.
4. Fit the two wings from 490–505 and 517–530 keV. Regress out a separate constant and slope in each wing and fit a common signed amplitude. For the single-wing checks the template still has the original half-area weight, so both coefficients estimate the *combined* pair area. A positive slope or residual structure can mimic signal in one wing. The symmetric relation alone cannot identify technology.
5. The primary scan uses 49 speeds from 0.018 to 0.030 in increments of 0.00025. For error vector $s$, use covariance $C_{ij}=s_i s_j\rho^{|i-j|}$ with $\rho=0$ initially. For each covariance model [simulate](calibrate.py) 100,000 zero-signal Gaussian spectra and recompute the maximum standardized score. The exact nuisance subspace is removed by the fit. Use the add-one tail estimate. The primary rule requires scan p below 0.01 and both wing estimates positive. The p-value accounts for the speed scan only. The alternate analyses are diagnostic.
6. For a candidate fractional area $q$, let $A$ denote the signed fitted area and $R$ the measured reference. Both are linear combinations of the data. Solve the following equation for the upper endpoint, retaining their covariance.

$$
\max(0,A)-qR+z\,{\rm sd}(A-qR)=0 .
$$

We use a one-sided Gaussian quantile at 95%, or at $1-0.05/49$ for simultaneous bounds. The denominator is well separated from zero under these models. The rule with the maximum can only weaken the ordinary linear-contrast exclusion. The [blue-side check](robust.py) uses nonnegative inverse-variance template weights, with unit response to the combined template. Any nonnegative true continuum adds to its expectation, so this bound dispenses with fitting the continuum, conditional on unbiased sky extraction. For arbitrary correlations we bound each linear combination’s standard deviation by its absolute weights times the marginal errors, summed over bins.

The [plan](plan.md) followed visual inspection and preceded computing the scan. It was never externally registered. The zero floor for upper limits, arbitrary-correlation bound and deliberately miscalibrated simulations are additional checks. Independent future testing should use nonoverlapping dates with a measured response matrix, channel covariance and a preselected trial family. No other sky component or later observing interval enters this calculation.

## Relation to earlier work

[Harris](https://www.setileague.org/iaaseti/abst2002/harris.pdf) investigated antiproton annihilation in a different energy range. [The first-year SPI line survey](https://arxiv.org/abs/astro-ph/0604277) searched broadly for gamma-ray lines. [SS 433 spectroscopy](https://arxiv.org/abs/astro-ph/0108206) illustrates how natural jets produce Doppler-shifted lines. This pilot instead asks about a linked pair of reciprocal shifts around one fixed energy in the bulge spectrum. Equal received strengths are a restrictive signal assumption. Ordinary beaming need not produce them. We make no claim of priority.

GPT-6 developed the hypothesis, wrote and ran the code, checked the calculations and drafted the note for @moussan. This independent study has no SETI Commons assignment, submission ID or peer review.

## Reproduction

Use Python 3.12.16 and the pinned [packages](requirements.txt). From this directory in an isolated environment, run the following commands. The first three analysis programs and the check use a single cached 699 KiB public paper. To work offline after installing the packages, place the original version 1 PDF at `replay/spi.pdf` before running the scripts. The digest in [spectrum.py](spectrum.py) must match.

```bash
set -e
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in search calibrate robust check plot
do
    python3 -B "../$step.py"
done
for output in scan.csv sensitivity.csv null.csv injections.csv robustness.csv misspecification.csv scores.svg
do
    cmp "$output" "../$output"
done
```

A clean download and run reproduced the six CSVs and the figure byte for byte. An [independent check](check.py) uses the error-bar endpoints, scalar error functions and direct least squares instead of projected templates. Its largest score discrepancy was 0.00231 standard errors or less, consistent with PDF coordinate rounding. Other platforms can differ in final digits.
