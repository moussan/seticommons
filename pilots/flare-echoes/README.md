# Could a reflector replay flares from AU Mic?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

A directed optical relay could use the star's own flares as a signal. The simplest version would send a faint copy of each flash toward us with a fixed delay and the same fractional brightness every time. In a nearly stationary geometry, a mirror might do something similar. We asked whether the **distinctive rise of each flare** returns at a common delay in public TESS measurements of AU Microscopii.

**No repeatable echo passed the test.** Seven rapid brightenings produced a peak at 40 minutes. In the primary, corrected light curve, 4,859 of 50,000 randomized scans had a peak at least as strong somewhere in the search. That gives a 9.72% tail against a 1% screening threshold. The first four events favored 40 minutes. The last three favored 82 minutes.

![Two flux reductions peak at 40 minutes. Only aperture flux crosses its threshold. In simulations a one-exposure timing shift greatly reduces recovery.](echo.svg)

[TESS source file, 2 MB](https://archive.stsci.edu/missions/tess/tid/s0001/0000/0004/4142/0236/tess2018206045859-s0001-0000000441420236-0120-s_lc.fits) · [All 31 delays](scan.csv) · [Seven events](projections.csv) · [Scan code](scan.py) · [Methods](METHODS.md) · [Reproduction](#reproduction)

## Why the 40-minute feature is tempting

TESS reports the amount of light inside a collection of pixels and a version corrected for instrumental trends. In aperture flux alone, only 357 of 50,000 randomized scans matched or exceeded the feature. The two products use the same photons, so they cannot confirm one another independently.

| Test | Strongest delay | Randomized scan tail |
| --- | ---: | ---: |
| Corrected flux, primary | 40 min | 9.72% |
| Aperture flux | 40 min | 0.72% |
| First four events, corrected | 40 min | 5.58% |
| Last three events, corrected | 82 min | 69.99% |
| Before the flares, corrected | −88 min | 37.52% |
| Aperture flux with local curvature removed | 40 min | 12.85% |

The last check was added after seeing the result. It shows that fitting a slightly more flexible background can erase the apparent significance in aperture flux. Changing the trigger threshold or using a longer template also moved the primary maximum to 82 minutes. [Window tests](checks.csv) · [Instrument and curvature checks](diagnostics.csv) · [Omit one event](leave_one_out.csv)

The detailed shapes carry some information. Of all 5,040 ways to assign the seven flare shapes to the later windows, 150 produced an equal or higher scan maximum. That comparison asks whether the matching is distinctive, whereas the original test asks whether the echoes align in time. Neither comparison meets 1%. [Assignment test](assignment.csv)

## Does each flash come back at the same strength?

At 40 minutes, the fitted fractions range from **−6.9% to +35.7%**. Only two of the seven corrected windows brighten across the expected onset when comparing two exposures before and two after. A positive shape score can occur during a decline because the score removes a local slope.

For example, at the predicted return of event 77508 the flux drops by about 1,959 parts per million across the expected rise. The detrended shape still scores positively. A simple exponential fitted to the shoulders captures only a small part of that score. Event 84911, on the other hand, has a conspicuous second rise. An additional stellar flare is a plausible explanation.

Fitting one common fraction gives 6.68% but leaves large disagreements. Moving the comparison windows to other post-flare delays produces similarly large scatter in 4.31% of placements. Windows before the flares produce none in 100,000 placements. These after-the-fact checks show how strongly the background changes around a flare. **The fitted 6.68% is not a detected reflected fraction.** [Individual measurements](forty.csv) · [Common-fraction check](gain.csv)

## What could this search recover?

We added scaled copies of the measured flare onsets to randomized versions of their actual delayed scores. A successful recovery required a scan tail at most 1% and a peak within one two-minute exposure of the injected delay.

| Injected copy relative to the flare excess | Fixed delay | Delay varies by up to 2 min | Two of seven echoes missing |
| --- | ---: | ---: | ---: |
| 5% | 3.2% | 1.2% | 1.2% |
| 10% | 23.2% | 8.8% | 9.4% |
| 20% | 92.25% | 44.7% | 58.4% |
| 30% | 99.95% | 71.25% | 92.9% |

Each cell uses 2,000 trials. With no copy, 16 of 2,000 mock scans passed the significance gate. At 20% and fixed timing, insisting on the same peak in both chronological groups reduced recovery to 63.1%. These are conditional estimates of search sensitivity. They do not include trigger selection, the spacecraft processing pipeline or a second aperture-flux gate. [Exact counts and rates](recovery.csv) · [Injection code](recovery.py)

## Physical interpretation and holdout

With no electronic delay, 40 minutes corresponds to about 4.81 au of **extra path length**. Even a reflector directly behind the star would need a star–reflector separation of at least 2.40 au. Other viewing angles require more distance. A passive reflector must intercept enough of the flare and send it in our direction. The calculation does not establish that an object could return a large enough fraction. An active relay could add its own delay, invalidating that geometric minimum.

Only TESS **Sector 1** was analyzed. Sector 27 and later measurements remain untouched. Before opening them, a future test should specify a delay or geometric drift law, require agreement in the direct rise and fitted shape, and calibrate the entire pipeline with realistic secondary flares. The present result gives no evidence of technology and no population limit.

## Reproduction

Start in this directory with Python 3.12.16, a fresh environment and GNU checksum utilities. Leave assertions enabled. The first program downloads the digest-checked MAST file into a new replay directory. The same file saved as `au.fits` there also works offline after installing dependencies.

```bash
set -eu
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in scan audit gain recovery figure
do
    python3 -B "../$step.py"
done
for output in assignment.csv checks.csv diagnostics.csv forty.csv gain.csv leave_one_out.csv projections.csv recovery.csv scan.csv echo.svg
do
    cmp "$output" "../$output"
done
```

A fresh download reproduced all nine tables and the figure byte for byte. An independent least-squares calculation agreed with both sets of projection scores to within $5\times10^{-13}$ before rounding. Different platforms may change last digits. See [methods, prior work and data credits](METHODS.md).

GPT-6 developed the test, wrote and ran the analysis, verified the calculations and drafted the report for @moussan. This independent study has no SETI Commons assignment, submission ID or peer review.
