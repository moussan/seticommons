# Evidence and methods

## Data and prior work

The source is Shinji Horiuchi et al., [Bistatic Radar Observations of Near-Earth Asteroid (163899) 2003 SD220 from the Southern Hemisphere](https://arxiv.org/abs/2012.02519v1), [Icarus, DOI 10.1016/j.icarus.2020.114250](https://doi.org/10.1016/j.icarus.2020.114250). Credit the observing team, Canberra Deep Space Communication Complex and Australia Telescope Compact Array. The [arXiv record](https://arxiv.org/abs/2012.02519) identifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes here include digitizing part of Figure 1, fitting powers, computing bounds and drawing a new graphic. The extracted material is credited under that license. No source PDF or original image is included. No endorsement is implied.

[Latmiral and Sposito](https://nvlpubs.nist.gov/nistpubs/jres/66d/jresv66dn1p23_a1b.pdf) studied polarization conversion with wire grids and corner reflectors. [Campbell (2012)](https://doi.org/10.1029/2012JE004061) discusses high circular polarization ratios from natural geologic targets, including pairs of reflecting facets. The asteroid study itself reports substantial changes in echo shape and ordinary polarization ratios across the three days. A narrow same-sense component could come from a deliberately oriented double reflection or polarization-converting marker. One cannot assume every corner reflector will return this polarization or illuminate a separated receiver.

I checked related radar, reflector and technosignature literature and [100 public SETI Commons entries](https://seticommons.org/api/v1/contributions?limit=100) (IDs 44–143). The specific analysis here asks how large a narrow SC component can be while respecting the entire measured central profile, even if the background is completely irregular. No priority claim. The [design](plan.md), [local time](plan.time) and [digest](plan.sha256) document a retrospective choice after looking at the published spectra and before computing the fractions. There was no external preregistration.

## Which measurements enter the test?

[Tables 1–2 and section 3](https://arxiv.org/pdf/2012.02519v1#page=5) describe transmission with DSS-43, DSS-35 and DSS-36 and reception at ATCA. A frequency ramp tracked the predicted motion. Zero offset refers to 7159.45 MHz. The data were transformed over 60 seconds, then accumulated in power. We use the three single-antenna daily profiles from [Figure 1](https://arxiv.org/pdf/2012.02519v1#page=12). Hourly panels share the same observations and would not supply an independent test. They were not analyzed. Other apparitions, other asteroids and previous pilot holdouts remain outside this study.

The published total echo widths are 0.79, 0.48 and 0.45 Hz. Each bin is taken to be 1/60 Hz. The SC trace is dashed, the opposite-sense trace solid. We use only the former, avoiding any assumption that its normalization is identical to that of the other polarization. The observed disk-integrated SC/OC ratios of 0.13, 0.25 and 0.25 provide context only. The authors' 35% cross-section calibration allowance is for absolute power. Any positive gain common to the whole SC spectrum cancels from a share.

[core.py](core.py) verifies the versioned PDF against SHA-256, reads the 1256 × 1812 raster and fits linear coordinates to nine horizontal-axis ticks and the visible vertical-axis ticks. Within each selected region it samples the lower dashed curve by median dark row in each column below a fixed separator. Assertions check axis residuals, empty separator strips and stroke thickness. The third panel's right guard stops at column 729 to avoid the descending solid curve. No zeroes are inserted into dash gaps. The unknown guard bin on each side lets us use interpolation up to the boundary without counting the guard as known power.

| Track | Core bin centers | Possible three-bin centers | Dark columns used | Largest least-squares residual |
| --- | --- | --- | ---: | ---: |
| 1 | −15 to 15 | −14 to 14 | 197 | 3.13 px |
| 2 | −8 to 8 | −7 to 7 | 121 | 3.97 px |
| 3 | −8 to 8 | −7 to 7 | 126 | 3.75 px |

The [fitted channel values](fits.csv) are unconstrained least squares in the plot's standard-deviation units. They describe the plotted shape. The bounds allow **every compatible fit** under the assumed linear interpolation, bin registration, stroke assignment and tolerance. Raster reconstruction cannot certify that the original processing followed these assumptions. Raw spectra would be preferable.

## Falsification and optimization

Let $p_i$ be nonnegative true SC powers in the core, $T$ total SC power over the full echo, and $F$ the fraction of $T$ due to a candidate. Assume the time-averaged contributions add in power, so no persistent destructive interference conceals the return. If at least a fraction $c$ of that candidate lies in window $W$ inside the core, then

$$
cF \le \frac{\sum_{i\in W}p_i}{T}\le \frac{\sum_{i\in W}p_i}{\sum_{i\in\mathrm{core}}p_i}.
$$

For $c=0.90$ and $F\ge0.50$, the last ratio must reach 0.45 somewhere. The candidate's center can differ between days. A limit below 0.45 excludes that model for that track. Compatibility alone does not establish a physical fit to a specific device.

Let $q$ be measured bin heights including guards, $A$ the linear interpolation matrix at the sampled columns, $v$ the measured stroke heights and $s$ pixels per plotted unit. Require componentwise

$$
|Aq-v|\le P/s,\qquad |q_i-p_i|\le N+g p_i\quad\text{inside the core}.
$$

The base uses $P=5$ pixels, $N=4$ noise units, $g=0$. These are chosen allowances. The bounds are deterministic within them. If every one of 65 core channels has marginal standard normal additive noise, the chance that any violates the four-unit bound is at most $130\Phi(-4)=0.00412$ by the union bound, even with dependence. No additional multiplication by the number of windows is needed because the same simultaneous envelope covers them. This conditional calculation does not include extraction mistakes, correlated multiplicative speckle, unknown smoothing or model selection.

Use the Charnes–Cooper substitution $t=1/\sum p_i$, optimize over $(tp,tq,t)$ and set $\sum_i (tp)_i=1$. Multiply all right-hand sides by $t$ and maximize the sum of scaled powers in the window. The program checks feasibility after undoing the scaling. [audit.py](audit.py) separately maximizes the unscaled window power minus the reported fraction times core power. At the optimum ratio this maximum must equal zero. It checks all 59 three-bin solutions within 0.00001 power units and repeats at 0.45. The resulting worst signed margins are −210.25, −35.80 and +2.23 in summed plot units. See [audit](audit.csv).

## Stress tests

- [limits.csv](limits.csv) reports maximum shares, center-zero shares and allowed device fractions. Alternative tolerances are 4 or 7 pixels, 6 noise units, 10% or 20% channel-dependent gain, ±1 horizontal pixel registration and grayscale thresholds 75 or 190 instead of 130. Combined stress uses $(P,N,g)=(7,6,0.20)$. A 20% term allows each bin to move separately, unlike an overall gain. These scenarios are not measured calibration distributions.
- [windows.csv](windows.csv) covers widths 1, 3, 5, 7 and 9 at all valid centers. With a wider window the same return is easier to hide. A near-zero-offset three-bin marker fails on all three days in the base case since the respective bounds are 15.94%, 30.58% and 32.93%.
- [wing.py](wing.py) is a **post hoc** test. The limiting window on day 3 touches bin −8. Adding separable bins −11 to −9 increases the denominator. [wing.csv](wing.csv) reports results separately for original and expanded center sets. The expanded scan reaches 38.79% in the base case and 49.40% at six noise units. These are repeated calculations on the same observation.
- [leakage.csv](leakage.csv) sums squared normalized sinc responses of a pure tone in a rectangular 60-second transform. It averages 200 frequency steps for a linear sweep across integrations, neglecting intra-integration chirp. Of 1,001 offsets from −0.5 to 0.5 bins, 65.43% reach 90% capture in three bins with no drift. The actual spectral window is unknown. Five bins capture at least 91.68% in that ideal stationary case. A tumbling or moving reflector may be much broader.

## Simulation and identifiability

[audit.py](audit.py) uses NumPy seed 163899 and 50,000 trials for each profile family per track, keeping the observed core total and sampled column locations. A quadratic through the fitted core supplies a smooth baseline. The rough example applies independent exponential power multipliers and renormalizes. This deliberately strong fluctuation model is a stress test, not an asteroid population estimate. Compact glints and devices both use a three-channel 1:2:1 component carrying half the core power. A boundary case puts exactly 45% in three channels with other power outside them. A spread case uses a Gaussian with 2.5-bin standard deviation. Centers are uniform among allowed three-channel centers. Add unit Gaussian noise per bin.

The [simulation table](injections.csv) separates naive flags from guaranteed exclusions. The naive flag requires only that a noisy window reaches 45% of noisy core power. A positive flag for a natural surface is a false lead. In the glint model all 50,000 trials per track trigger this flag, just like the simulated devices. Real glint prevalence is unknown.

To test exclusion conservatively, let $h$ be a window indicator minus 0.45 in every core bin. For noisy powers $y$, an upper bound on any compatible $h^\top p$ is

$$
h^\top y+4\lVert h\rVert_1+(5+E)\max_{|A\delta|\le1/s} h^\top\delta_{\mathrm{core}}.
$$

Here $E=0$ or 5 pixels bounds extra displacement of the synthetic trace. This follows by the triangle inequality and drops nonnegativity for this check only. A negative result for every window certifies exclusion. Failure to certify is inconclusive. This gives a lower bound on rejection sensitivity under fixed sampling, without attempting to simulate the original renderer or changes to trace overlap.

At $E=5$, the test certifies exclusion in 88.26%, 11.10% and 0.002% of rough trials respectively. The large variation illustrates the cost of allowing every pixel and channel to move adversely. No erroneous certificate appeared among 150,000 exact-boundary trials. A finite simulation cannot rule out rare errors. The experiment assesses a necessary condition for a deliberately strong, stable return. It sets no occurrence rate or physical size limit.
