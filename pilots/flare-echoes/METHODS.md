# AU Mic echo test, evidence and limitations

## Data and credit

This study uses NASA Transiting Exoplanet Survey Satellite (TESS) mission measurements from the Mikulski Archive for Space Telescopes (MAST) at the Space Telescope Science Institute. NASA's Explorer Program supports the US institutions participating in TESS. The Association of Universities for Research in Astronomy operates STScI for NASA under contract NAS5-26555. We thank the TESS team and its Science Processing Operations Center (SPOC).

- [MAST target directory](https://archive.stsci.edu/missions/tess/tid/s0001/0000/0004/4142/0236/) and [exact FITS product](https://archive.stsci.edu/missions/tess/tid/s0001/0000/0004/4142/0236/tess2018206045859-s0001-0000000441420236-0120-s_lc.fits). TIC 441420236, Sector 1, Camera 1, CCD 4, release 42, July–August 2018. Times are BJD in TDB minus 2457000. Cadence identifiers are from the source file.
- SHA-256 `fe601f0f82b7d89c4d303e3c3acaa43efb61e38976b47482efce577e0029c9c3`. [echo.py](echo.py) rejects changed input, including a later reprocessing of the same sector. Archive the matching release for long-term reproduction.
- [MAST data use](https://archive.stsci.edu/publishing/data-use) and [mission credits](https://archive.stsci.edu/publishing/mission-acknowledgements). This is a standard public NASA SPOC product. Only derived statistics, original code, a new graphic and notes are included here.

## Context and testable prediction

[Gilbert et al.](https://arxiv.org/abs/2109.03924) studied flares and rotation of AU Mic. [Mann et al.](https://arxiv.org/abs/1808.07029) developed a framework for finding faint planetary echoes. [Bromley et al.](https://arxiv.org/abs/2105.14102) searched for scattered light from disks. [King and Bromley](https://arxiv.org/abs/2505.08921) modeled echoes of resolved flares. [Lacki](https://arxiv.org/abs/1903.05839) considered specular reflections as a possible technosignature. A check of 100 public SETI Commons contribution summaries also found work on AU Mic radio observations and TESS optical pulses. These precedents make a delay alone insufficient evidence of an engineered origin.

Our narrower question is whether a common delay **and gain** reproduce individual rising shapes, with both time alignment and correct event assignment tested. No priority claim is made. A compact relay has predicted excess flux $E_i(t)=f F_i(t-\tau)$ for every event $i$ in this simplified model. Here $F_i$ is the direct excess, $f$ is a positive gain in observed flux and $\tau$ is a fixed delay. A passive geometry with separation $r$ and angle $\theta$ between the star-to-reflector direction and line of sight gives $c\tau=r(1-\cos\theta)$ for a distant observer. This is the extra path with no processing time. We used [JPL constants](https://ssd.jpl.nasa.gov/astro_par.html) for the scale. Different stellar viewing angles, occultations, beam drift and time-variable gain can all spoil the prediction. Finite integration can smear a return between samples.

The [local design](plan.md), [digest](plan.sha256) and [local timestamp](plan.time) record the main prediction and gates before flux inspection. This was an exploratory analysis. The design did not lock every implementation detail. In particular, the numerical persistence cut, split convention, simulation settings, curvature check and residual analysis should not be interpreted as independently registered tests.

## Defining triggers

There are 20,076 rows with consecutive cadence identifiers. We require quality zero and finite time, corrected flux (PDCSAP) and simple aperture flux (SAP), leaving 17,687 rows. Requiring 50 clean neighboring samples on either side yields 8,558 possible centers. Nominal cadence is two minutes. The actual 20-cadence time differences for the seven triggers range from 39.9987 to 39.9996 minutes.

For each eligible center $i$, form $J_i=(p_i+p_{i+1}-p_{i-1}-p_{i-2})/2$ in corrected flux. Set the robust scale to 1.4826 times the median absolute deviation of eligible jumps from their median. Require $J_i$ above eight scales and the median from $i+2$ through $i+4$ above the average of $i-2,i-1$ by five scales. Keep the first qualifying center and skip centers within the following 100 cadences. The windows do not overlap. Events need not be physically independent. In particular the last two are separated by only 101 samples. The gap check drops the second. These are rapid brightening candidates, with no independent classification.

## Alignment and assignment

For offsets −2 to +4, remove a constant and linear slope from the direct segment and each trial return segment separately. Divide by the robust scale of differences of consecutive good samples divided by $\sqrt{2}$. This scale standardizes scores without assuming white noise when computing the randomized tail. Call the resulting direct vector $v_i$ and a delayed vector $w_{i,k}$. Compute

$$
z_{i,k}=\frac{v_i\cdot w_{i,k}}{\|v_i\|},\qquad S=\max_{k=15,\ldots,45}\mathrm{median}_i(z_{i,k}).
$$

Under an ideal copy, the projected signal is $f\|v_i\|$. Dividing by $\|v_i\|$ again gives an individual fractional estimate. Negative values are retained. We choose the earliest maximum in case of ties. [scan.py](scan.py) computes all scores. [audit.py](audit.py) checks the 434 projections in the two channels independently by explicit least squares.

For each surrogate independently shift each event's complete row by a uniformly random number of lag bins with wraparound. This preserves each row's values and cyclic structure while disrupting a common alignment. Recompute the maximum and use $(1+N_{\ge S})/(1+N)$ with $N=50{,}000$ for the main analysis. The randomized statistic includes the delay search. It does not correct for selection of this star or for choosing a different analysis after inspection. The 1% gate applies to corrected flux. For consistency we look for a coincident peak in both chronological groups and in aperture flux. No claim depends on selecting the most favorable channel. Omitting each event in turn uses 20,000 surrogates per omission.

Row exchangeability under cyclic shifts is a strong approximation. Flare decay can make the first and last delay bins systematically different. The rotation test does not model the stellar flare process. The negative-delay control measures the same template direction in earlier windows. The separate reassignment diagnostic enumerates all $7!$ permutations of direct unit templates across delayed segments, retaining the seven observation times. It scans the same delays for each assignment. Unequal template quality and similar shapes limit this test. The median pairwise cosine of normalized shapes was 0.676.

## Follow-up diagnostics after inspection

At 40 minutes, [forty.csv](forty.csv) reports the two-sample jump relative to the preceding two samples in parts per million. For each event we fit a nonnegative exponential plus a constant to offsets −10 through −3 and +5 through +12 about the proposed echo. The seven tested points are omitted. We minimize squared error over decay times of 4, 6, 10, 16, 24, 40 and 60 minutes. The fitted curve is projected onto the same detrended template. A constant-only fit can give a nominal timescale even when its exponential amplitude is zero. These fits cannot account for all stellar variability.

The curvature variant removes a quadratic from each segment. The background, centroid and position controls project each ancillary series onto the primary corrected templates after linear detrending. They do not rule out every instrumental effect. No pixel data were used.

[gain.py](gain.py) fits the unconstrained least-squares common fraction using $z_i=f\|v_i\|+\epsilon_i$ at the selected delay. We compare the residual sum of squares with 100,000 independent lag draws, one per event, separately before and after the direct flares. Because the fit allows either sign, adding exactly the same fractional copy to all controls leaves this scatter unchanged. The score noise can vary across events. The time was chosen using the data. These fixed-time diagnostics do not provide calibrated exclusion probabilities. Zero exceedances in a finite simulation do not mean zero probability.

## Recovery experiment

[recovery.py](recovery.py) uses a new independent circular rotation for each observed row and trial. Add a simulated copy of the measured seven-point onset above its first two samples' mean, zero before the window and decaying exponentially from the final value on a 10-minute scale afterwards. The injection is projected into all 31 delayed windows with the original direct templates. The linear detrending operator is an orthogonal projection, so taking a dot product against a detrended template removes the constant and slope of the injection automatically.

The central delay is uniform over the 31 bins. Timing jitter independently adds −1, 0 or +1 cadence with equal probability to each event, even at the scan boundaries. Partial coverage sets two random gains to zero. Each of 2,000 trials per setting gets its own 999 surrogate scans, with the injected signal also present in the randomization. At least four of seven rows must meet or exceed the original median maximum at a common lag for that surrogate to count. The code encodes the 31 comparisons as bits and checks the rotation count against direct medians in a case from every batch. It also verifies the expected signal at the exact echo delay.

The null false-alarm count uses significance alone. Recovery additionally requires localization within one cadence. The stricter split column requires identical winning lags for the two halves and the full sample. The largest binomial Monte Carlo standard error for one recovery estimate is about 1.12 percentage points. All simulations condition on these seven selected templates. They inherit flare noise and any real delayed features. They do not establish an absolute detection efficiency for an observatory or a limit on reflector size.
