# How the eclipse test works

## Prior work, scope and provenance

[Mueller et al., Icarus](https://doi.org/10.1016/j.icarus.2009.07.043) observed mutual shadows in the (617) Patroclus–Menoetius system with the Infrared Spectrograph aboard NASA's Spitzer Space Telescope. They reported cooling and studied thermal inertia using a binary thermophysical model. The eclipse and the cooling were already known. Credit the authors, the Spitzer mission and the IRS team for the observations and reductions.

The [NASA technosignatures workshop report](https://arxiv.org/abs/1812.08681) and [Lazio on Solar System technosignatures](https://arxiv.org/abs/2606.13797) supply context on looking for local artifacts. I also searched the literature for asteroid eclipse cooling and thermal regulation and screened 100 [public SETI Commons records](https://seticommons.org/api/v1/contributions?limit=100) (IDs 43–142). The contribution here is to use a pure shadow as a test of a specified brightness floor, quantify how correlated errors and rotation undermine that test, and construct passive examples. No claim of priority.

The sole numerical source is [arXiv 0908.4198v1](https://arxiv.org/abs/0908.4198v1). Its [license](https://arxiv.org/licenses/nonexclusive-distrib/1.0/) authorizes distribution by arXiv. This repository does not mirror the paper, artwork or individual spectral samples. It provides original code, derived band summaries, model outputs and a new chart. [extract.py](extract.py) retrieves the PDF directly from arXiv and checks its SHA-256 digest before use.

The [design note](plan.md) records the hypothesis after inspecting the paper and plotted trends but before computing band averages. Its [timestamp](plan.time) and [hash](plan.sha256) are local records only. Only event 1 enters the numerical analysis. The paper also reports a second event. Its fit summaries have been seen, so a genuinely blind confirmation should use a new eclipse. We did not extract or fit event 2 spectra or use earlier projects' reserved samples.

## Observations and extraction

[Tables 2–3 and Figure 2](https://arxiv.org/pdf/0908.4198v1#page=15) describe an unresolved pair at 5.947 au from the Sun. Patroclus blocked sunlight from reaching part of Menoetius without occulting it as viewed from Spitzer. Use the [Figure 3](https://arxiv.org/pdf/0908.4198v1#page=20) upper-panel ratios of observation 1.2 (24 June 2006, 22:47 UT) and 1.7 (25 June, 04:12 UT) to 1.0 (24 June, 18:40 UT). These times denote starts of roughly six-minute observations. Only 1.2 is the test. The aftermath uses the same denominator and may still include cooling, so it is a descriptive check.

The two symbol types identify the lower eclipse and upper aftermath traces. Map linear axis endpoints to 5–35 µm and 0.6–1.4 in flux ratio. Within each chosen band use vertical error-bar midpoints and half-lengths. Check each midpoint against its matching symbol and reject clipped bars. The pinned vector indices depend on the PDF version. [verify.py](verify.py) separately fits all major ticks, including the opposite vertical axis, and reads the symbols' center strokes directly. The [largest discrepancy](audit.csv) is below 0.0000067 in ratio.

The bands sample short, intermediate and long wavelengths while avoiding the very noisy short end and order joins. Each statistic is an equal-weight mean of channel ratios. It is neither a ratio of integrated fluxes nor a bolometric luminosity. A spectrally narrow source could be diluted. The IRS spectrum includes natural emissivity features, and different orders were scaled during reduction. No time-resolved raw detector data enter this test.

## Decision rule

Define $m$ as the channel mean for one band and $r$ its true eclipse signal divided by the unshadowed signal at the same phase. Write

$$
\log m = \log r - d + e, \qquad e\sim N(0,s^2).
$$

Here $d$ is the log decline of the hypothetical unshadowed reference between visits. For $d\le D$, a one-sided upper limit is

$$
U=m\exp[D+\Phi^{-1}(1-0.05/3)s].
$$

Use the 98% floor as an engineering specification. Reject the joint hypothesis if any $U<0.98$. The critical value 2.12805 controls nominal family error for this one test under the specified marginal Gaussian errors even if the three bands are dependent. The paper was already inspected and the variances are estimated. The coverage is conditional and exploratory. Alternative error and drift assumptions are sensitivity checks, with no selection of a winning model by significance.

For a component that maintains a constant brightness fraction $f$ of the unshadowed reference through the event, the residual emission is nonnegative. Thus $f\le r\le U$ at the stated coverage. This applies to the same channel-averaged fractional metric. Under the conservative fixed-baseline calculation at least 2.73% of the short-band reference would have to be variable. Allowing the illustrative rotation reduces this to 1.15%. A component regulated to 98% of **its own** output would instead satisfy $0.98 f\le r$. Neither calculation measures the fractional area of engineered material.

### Error assumptions

Treat each plotted half-bar $s_i$ as a one-standard-deviation scale for channel ratio $y_i$. The paper [estimates 3% systematic flux uncertainty](https://arxiv.org/pdf/0908.4198v1#page=19). The full covariance is unavailable. The alternatives below approximate log errors by fractional errors, with $S=\sum_i y_i$.

- **Independent** uses $s=\sqrt{\sum_i s_i^2}/S$. Optimistic because neighboring channels and the reference spectrum can share errors.
- **Gain** assumes an independent 3% gain for each visit shared across channels, plus independent residuals. Use $s^2=2(0.03)^2+\sum_i[s_i^2-2(0.03 y_i)^2]/S^2$. Verify that each bracket is nonnegative. This decomposes the plotted errors rather than adding a second calibration term.
- **Coherent** puts the errors within each band in perfect positive correlation, $s=\sum_i s_i/S$. This maximizes the linearized mean variance at fixed marginal scales. It does not protect against bias, heavy tails or underestimated error bars. This is the conservative comparison in the main report.

### Rotation sensitivity

Section 2 reports an optical peak-to-peak amplitude of 0.070 mag and a 103.02 h period from 1996. For an illustrative double-peaked magnitude sinusoid with these values, maximize the fading over the unknown initial phase. With $\Delta t=4+7/60$ hours,

$$
D=0.4\ln(10)\times0.070\,|\sin(2\pi\Delta t/103.02)|=0.016018.
$$

This permits a 1.59% fade. This scenario illustrates sensitivity. The infrared light curve and full range of changes remain unknown. The viewing aspect and surface thermal pattern can change. In the coherent case the short-band fixed-baseline upper limit is 0.972747. The fractional fade to reach the threshold is $1-0.972747/0.98$, about 0.74%. The gain model with this rotation allowance lands within 0.001 percentage points of the threshold, too close for a reliable decision. See [bands](bands.csv) and [drift](drift.csv).

## False exclusions and power

[test_heat.py](test_heat.py) generates 200,000 three-band standard normal draws and an independent common normal with NumPy seed 6172006. Reuse them to compare scenarios. Each simulation applies the log model to a common true brightness ratio from 0.80 to 0.98. The [trial table](trials.csv) gives the fraction with any upper limit below 0.98. At 0.98 this is a false exclusion. At lower ratios it is sensitivity. The rotation-aware rule always allows $D$ even when the simulated drift is zero.

For internally coherent but mutually independent bands, treating all channels as independent gives 148,308 false exclusions in 200,000 trials at the floor with zero drift. Accounting for within-band correlation gives 9,941. The rotation-aware rule yields 4,056 with zero drift and 9,941 at maximum fade. These rates depend on the assumed errors. They cannot establish empirical telescope false-alarm rates. The binomial standard errors describe Monte Carlo variation only.

For independent bands the exact exclusion probability used to check the simulations is

$$
1-\prod_j\left[1-\Phi\left(\frac{\log(0.98/r)+d-D}{s_j}-2.12805\right)\right].
$$

For 90% power against $r=0.90$ with zero actual fade and equal log errors, solve for $s$ using a single-band rejection probability of 0.90 under perfectly shared errors or $1-0.1^{1/3}$ under independence. This gives 0.02028 or 0.03117 respectively. A future test should measure both covariance and the unshadowed rotation curve, then freeze the decision rule on an independently selected event.

## A natural alternative

[passive.py](passive.py) uses a deliberately simple isolated surface layer. When sunlight stops, areal heat capacity $C$ and emissivity $\epsilon=0.9$ give $C\,dT/dt=-\epsilon\sigma T^4$. Integrating gives

$$
T(t)=(T_0^{-3}+3\epsilon\sigma t/C)^{-1/3}.
$$

Check this solution against numerical integration to within 0.000001 K. For projected area fraction $a$ at the cooler temperature, predict each channel as $1-a+a B_\lambda(T)/B_\lambda(T_0)$ using the Planck function. Average over the actual channels. The [grid](passive.csv) spans three starting temperatures, three durations, seven capacities and six area fractions. The last column is the analytic probability of failing to reject under independent bands with full internal coherence, the rotation allowance and zero actual fade.

This demonstration ignores the moving shadow, depth-dependent conduction, surface roughness, multiple initial temperatures and mutual heating. It shows non-uniqueness and supplies no fitted material properties. The original authors' thermophysical treatment is much more detailed. A new experiment would need to distinguish a powered reservoir from passive thermal inertia and small shadow coverage before interpreting a stable brightness as unusual.
