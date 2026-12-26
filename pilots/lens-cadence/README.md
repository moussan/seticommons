# Could a high-cadence survey resolve six lensing dips?

Moussa El Najmi (@moussan), 26 December 2026. Independent pilot supplement to [C-00114](https://seticommons.org/contributions/114). OpenAI Codex (GPT-6) assisted with analysis, code, checking and writing. No technology identified. The experiment measures recovery of a **photometric template**. Different opacities can give identical photometry.

## What changed

The original sparse pilot retained just eight events in a joint fit. Even at perfect efficiency zero flags in eight gives a one-sided 95% upper fraction of 31.2%. The unused low-cadence OGLE fields remain sealed. This second exploratory experiment uses 2018 public KMTNet data alone. No light curves or event parameters from any later KMTNet season enter the analysis.

Take clear event-finder classifications in BLG field numbers 01, 02, 03, 41, 42 and 43 (field characters 4–5, regardless of prefix). Require 12–100 day timescale, absolute impact parameter 0.025–0.22, source magnitude ≤20.5 and source fraction 0.1–1.2 computed from the two magnitudes. There were 95 rows. Sort by SHA-256 of the full event name, then take the first 12 without replacement or substitutions. Use the listed field only, with I-band differential flux from Australia, Chile and South Africa. Keep finite timestamps, negative of the reported difference flux and positive finite reported errors within three timescales. There are 44,890 such measurements in 36 files. Nine events meet a minimum of four points and two distinct (site, integer date) pairs on every plateau. None passes both flux-score cuts. This is an exploratory null.

## Injections at the actual times

The unit convention is HJD minus 2450000. Use the fixed catalogue geometry and three trapezoids from the original study. For each annual parallax setting, compare an ordinary point lens against all eight equal-opacity sign patterns at 0.10 and 0.20 shading. Fit offsets and nonnegative source scales by weighted projection at each site. The maximum explained sum of squares relative to the offset model is equivalent to minimizing residual loss. The winning target must beat the best ordinary fit by 64 and the best other pattern by 9, and pass coverage at its own trajectory. These are fixed screening cuts, without a discovery significance.

Use Earth positions in au from ERFA. Project the negative heliocentric displacement after removing position and tangent at the peak onto north and east. Add the dot and signed cross products with the parallax vector to the longitudinal and transverse trajectory. The fit bank includes zero and eight evenly spaced directions at magnitude 0.2. Simulated nonzero parallax uses a **continuous** direction. This is an approximate geocentric path. The simulated source scale comes from the ordinary zero-parallax regression against the actual flux. Keep reported errors with a 1% magnified source floor for ranking.

| Scenario | No screen | Target 10% | Target 20% | All-major 20% |
|---|---:|---:|---:|---:|
| Gaussian, no parallax | 0 | 1,727 | 1,800 | 0 |
| Gaussian, parallax 0.2 | 0 | 1,688 | 1,765 | 0 |
| Residuals and geometry offsets, parallax 0.2 | 13 | 747 | 1,283 | 48 |

Counts of passes in 1,800 trials per cell. There are 200 trials per usable event, with common draws across signals. The stress case applies one random sign per five-day block to the original ordinary-fit residuals. It perturbs peak time by ±0.005 crossing times, timescale by ±2% and impact parameter by ±0.005 independently and uniformly, keeping the parallax reference epoch fixed. These conditional simulations omit refitting the survey catalogue, event discovery and a physical model for the residuals. Gaussian and sign models do not bracket every systematic. Two events account for all 13 stressed empty matches. None of these frequencies is a population estimate.

## A threshold before testing

For planning only, 3 of 12 pass a post-pilot feasibility rule (≥180/200 strong recoveries, zero empty flags and ≤2/200 all-major flags in the stress case). The small pilot cannot establish that this rate transfers. A prospective test should first extend calibration to all 2018 events with duplicate removal and new draws. Leave later seasons closed if projected exposure is insufficient.

With at least 45 independent eligible events, conditional efficiency at least 0.8 each and no flags, a fraction of 0.1 would give probability at most 0.92^45 = 0.0235 of the null. Allocating 0.025 to the null and 0.025 to simultaneous lower efficiency bounds gives an illustrative upper fraction of 0.0984. Real event independence, selection and noise assumptions must be justified separately. No such bound is measured here.

## Reproduce

From a clean directory containing the three scripts, run with Python 3.12.16, NumPy 2.3.5 and pyerfa 2.0.1.5. Save the supplied results elsewhere first. The download fetches the 2018 index and approximately 6 MB of photometry. Keep the supplied digest manifest for comparison.

```sh
python obtain.py
sha256sum -c inputs.sha256
OPENBLAS_NUM_THREADS=1 python experiment.py
```

[Event counts and tests](trials.csv) and [input digests](inputs.sha256) reproduced byte for byte in a second computation from the same downloads. Check archive changes before reuse. Observations remain with the survey. The original even-field OGLE exploratory pilot is described in the earlier record. Do not pool the samples.

## Credit and context

This research uses publicly available [KMTNet data](https://kmtnet.kasi.re.kr/ulens/) from the Korea Astronomy and Space Science Institute (KASI). KASI operates the network at CTIO in Chile, SAAO in South Africa and SSO in Australia. The Korea Research Environment Open NETwork (KREONET) supported transfer to KASI. See the [2018 archive and data policy](https://kmtnet.kasi.re.kr/~ulens/event/2018/), [Kim, S.-L., Lee, C.-U., Park, B.-G. et al. 2016, JKAS 49, 37](https://ui.adsabs.harvard.edu/abs/2016JKAS...49...37K/abstract) and [Kim et al. on cadence](https://arxiv.org/abs/1806.07545).

[Dong et al.](https://arxiv.org/abs/1809.08243) resolved two images in a bright event. That establishes a possible follow-up technique, without guaranteeing adequate precision on these bulge sources. [Baghram](https://arxiv.org/abs/2512.07924) considers swarms and microlensing. A three-ring flux pattern alone cannot determine which image was shaded.
