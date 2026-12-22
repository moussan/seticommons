# Could seven orbiting screens look like one planet?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026 in Calgary · Research and code assisted by GPT-6**

If seven objects take turns passing in front of a star, the apparent period could be one seventh of the true orbital period. The transit duration would then be too long for an ordinary circular orbit around that star. Small intentional differences in the gaps between objects could also repeat as a distinctive pattern in the transit times.

We tested those two predictions together. **Of 72 stars with enough timings, only KOI 144.01 passed the geometry screen. The timing prediction made its fit worse on later data.** The strongest timing result came from a different star that failed the geometry test. No target passed both.

![One of the 72 points lies in the required density band. Its held-out timing improvement is negative.](timing.svg)

[Timing results for 72 hosts](observed.csv) · [Coverage for 144 objects](coverage.csv) · [Injected signals](injections.csv) · [Local plan](plan.md) · [Exact data queries](inputs.json)

## Two predictions from one orbit

Suppose seven nearly massless, opaque screens of the same apparent size share a circular orbit. Assume the same impact parameter, negligible differential radiation pressure, and maintained relative longitudes over the observations. This model requires stable relative motion or active control. It makes no claim that such a system can be built or persist unaided.

**The geometric prediction.** At true period $P = 7p$, successive events arrive about $p$ days apart. For a short transit with a fixed chord the apparent speed is approximately $2\pi a/P$. A circular fit at $p$ therefore gives $(a/R_*)_{fit} \approx (a/R_*)_{true}/7$. Since the inferred stellar density scales as $(a/R_*)^3/P^2$, the fit gives roughly one seventh of the true density. The screening variable is $Q = (1.408 M_*/R_*^3) / \rho_{fit}$, where the stellar mass and radius are in solar units, and both densities are in grams per cubic centimetre. We use $7/1.5 \le Q \le 7×1.5$. The factor 1.5 is an exploratory tolerance. It is not a confidence interval. Errors in impact parameter, dilution or stellar radius can move targets in or out. A natural eccentric planet transiting near apastron can mimic a low density. In the short-transit approximation an eccentricity of about 0.571 can give a factor of seven at apastron.

**The timing prediction.** Give the seven objects small offsets in longitude proportional to the word

$$
c=(0,+1,+1,-1,+1,-1,-1).
$$

The positive positions 1, 2 and 4 are the nonzero squares modulo seven. Its circular autocorrelation is 6 at zero shift and −1 at each other shift. Before missing events or detrending, power is equal across the three nonzero pairs of Fourier harmonics. A single sinusoid cannot reproduce the full sequence. Both signs of the pattern are allowed. The design is deliberately narrow. Other sequences and perfectly uniform rings can escape the test.

With transit number $N$, the residual in minutes is $A c[(N+s)\bmod 7]$ after accounting for a local ephemeris. The phase $s$ and signed amplitude $A$ are learned once on early timings. For KOI 144.01, $p=4.176254191$ days would imply a ring period of 29.2338 days. A five-minute advance or delay would correspond to a longitude displacement of just 0.0428 degrees. These are illustrative scales, not measured objects.

## What was tested

The sample is restricted to Kepler Object of Interest numbers **below 200**. This preserves the higher-numbered test set from [an earlier experiment on modulation of transit depths](https://seticommons.org/contributions/111). The studies share a pilot population. This test uses transit timing and a density prediction from orbital geometry. It is neither an independent replication of the depth study nor a search over multiple ring sizes.

The [local plan](plan.md) and [timestamp](plan.time) record the design before the two sample extracts were analyzed. Public metadata and example rows were checked for access first. There was no external preregistration or independent peer review. The pilot was conducted outside the official SETI Commons desk.

| Selection | Remaining |
| --- | ---: |
| NASA cumulative catalog, KOI below 200 | 234 objects |
| Listed as confirmed or candidate | 164 |
| Fit type, chord, size and density cuts | 144 |
| Matched timing catalog | 126 |
| Period agrees to 0.1% and at least eight usable cycles | 84 |
| One object per host | 72 stars |
| Geometric match with enough timing coverage | 1 star |

The Holczer timing table supplied 25,667 events on 139 objects. An initial 3,572 events failed flag, overlap or measurement criteria. The selected sample contained **15,359 usable times in 2,487 groups**. The publication's event indices preserve observing gaps. All KOI-to-host matches and raw counts were checked against the catalog ephemerides.

| KOI | Density ratio Q | Usable groups | Included events in those groups | Outcome |
| --- | ---: | ---: | ---: | --- |
| 144.01 | 8.486 | 36 | 228 | Prediction worsened late fit |
| 179.01 | 5.666 | 6 | 34 | Below the eight-group minimum |
| 179.02 | 4.987 | 0 | 0 | Missing from the timing catalog |

The latter two share a star. A missing or insufficient series supplies no timing constraint. KOI 144.01 has a fitted density of 0.30785 with catalog errors of +0.44880 and −0.00130. Moving the density up by that quoted error alone changes Q from 8.49 to 3.45, outside the band. This post-selection check illustrates why the geometric match is weak.

## How the prediction was scored

1. Group the real event numbers by the integer part of $N/7$. Keep groups with at least five usable events. Fit inverse-variance weighted intercept and slope separately within each group and project both data and every trial waveform off those two trends. This removes slow variation at the cost of some signal power.
2. Train on the first half of the groups, rounding down. For each of seven circular shifts fit a signed amplitude. Freeze the shift and amplitude giving the largest training improvement. Train separate sine and cosine pairs at the first three harmonics as alternative models.
3. Predict the later groups. The score $\Delta\chi^2$ is the trend-only weighted residual sum of squares minus that with the frozen prediction. A positive value means improvement. The score need not follow a standard chi-square law.
4. In 19,999 conditional randomizations, reassign a random circular shift independently to each validation group, preserving its times, weights and missing observations. Keep the amplitude fixed. Count scores at least as large as the observed score, including ties, add one and divide by 20,000. The seeded simulation uses 20261221 plus the host KIC number. Multiply the tail fraction by 72 for the family-wise screen, capped at one.
5. Require a positive score exceeding all three sinusoid scores, a corrected tail at most 0.05 and a geometric match. No scan of other ring orders was performed.

The conditional reference assumes that cycle phases are exchangeable. It is a diagnostic, not a proof of random phase in real stars. Cadence aliases, spot crossings, unmodeled timing variations, clock systematics and nearby planets can violate it. The same photometry underlies the timing and transit fit. Do not multiply evidence from these two screens as if statistically independent.

## Results and sensitivity

For **KOI 144.01**, the early fit gave a signed amplitude of +1.064 minutes at shift zero. It yielded $\Delta\chi^2=-4.620$ on the late sample, compared with +0.708 for the best sinusoid. The randomization tail was 0.44855. A negative validation improvement fails the prediction directly.

Across the 72 stars, 19 improved and seven beat both zero and all sinusoidal alternatives. The largest improvement was +6.359 for **KOI 128.01**. Its unadjusted tail was 0.0035 and its adjusted value was 0.252. Its density ratio was only 1.477. Selecting that star on the strongest timing result alone would have been misleading.

We added the fixed word to the actual timing residuals using both signs and all seven phases per star, then repeated the full timing analysis. Exact recovery required the timing cuts plus the correct sign and phase.

| Offset per screen | Exact recovery on all 72 hosts | Exact recovery on KOI 144.01 |
| --- | ---: | ---: |
| 1 minute | 366 / 1,008 | 0 / 14 |
| 5 minutes | 774 / 1,008 | 14 / 14 |
| 10 minutes | 878 / 1,008 | 14 / 14 |

These 14 alternatives per star reuse the same noise. Injecting into published timings skips light-curve extraction, event rejection and changes in inferred transit shape. The experiment shows sensitivity to some imposed offsets in retained data. It gives no survey completeness or civilization frequency estimate.

## Reproduce the work

The [query log](inputs.json) includes the three public URLs, normalized row counts and SHA-256 digests. The download totals about 1.4 MB. Raw source tables are not redistributed. VizieR headers with changing timestamps are stripped, units and separator rows are removed, and rows are sorted. NASA line endings are normalized. The fetcher stops if the published inputs change.

Tested with Python 3.12.16, NumPy 2.3.5 and pandas 2.2.3 on Linux. Only the cross-check needs pandas. From the study directory with these packages installed, run

```sh
set -e
sha256sum -c MANIFEST.sha256
python3 verify.py
mkdir replay
cd replay
export OPENBLAS_NUM_THREADS=1
python3 ../analyze.py
python3 ../crosscheck.py
python3 ../figure.py
for f in observed.csv coverage.csv injections.csv summary.json timing.svg
do
    cmp "$f" "../$f"
done
```

A clean download and repeat run reproduced the numerical files byte for byte on the test machine. A second implementation estimated periods directly from event epochs, projected by least squares and reproduced all 72 selections, phases and deterministic scores to within 1e−9. It used a different Monte Carlo seed and also selected no leads. Different numerical libraries may change final digits and borderline randomization counts.

## What comes next

A stronger test would use new stars outside the Kepler sample, independently measured stellar densities and individually fitted transit times. Define the density uncertainty criterion and sampling alias veto in advance. Inject offsets into light curves before detection and refit. A repeatable anomaly would still need a new instrument, an independent season and checks against natural orbital dynamics. This pilot only tested one sufficiently sampled object in the selected geometry range.

## Data and related work

- [NASA Exoplanet Archive, cumulative KOIs](https://doi.org/10.26133/NEA4) and [column definitions](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html). This research made use of the NASA Exoplanet Archive, operated by the California Institute of Technology under contract with NASA.
- [Holczer et al. 2016](https://doi.org/10.3847/0067-0049/225/1/9), via the [VizieR catalog service at CDS, Strasbourg](https://doi.org/10.26093/cds/vizier.22250009), Tables 2 and 3. Section on short-period modulations discusses sampling and stellar activity.
- [Kipping 2014](https://arxiv.org/abs/1311.1170) describes alternative causes of discrepancies between transit and stellar density.
- [Wright et al. 2016](https://arxiv.org/abs/1510.04606) discuss artificial transit patterns and density anomalies. [Clement et al. 2022](https://arxiv.org/abs/2204.14259) propose mathematical beacons using resonant chains.
- [Raymond et al. 2023](https://arxiv.org/abs/2304.09209) analyze horseshoe systems and timing signals. Their [related work on rings](https://arxiv.org/abs/2304.09210) shows the importance of perturbations.

The proposed contribution is the joint prediction of a sevenfold density discrepancy and a specific, small, recurring timing offset. Neither co-orbital beacons nor transit anomalies are new ideas. No claim of priority is made.
