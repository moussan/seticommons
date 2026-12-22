# Selective D2 filling with D1 as an internal control

## Source and prior work

We use only [Table 6, p. 15](https://arxiv.org/pdf/2205.01623v2#page=15) of [A. B. Langeveld, N. Madhusudhan and S. H. C. Cabot (2022)](https://doi.org/10.1093/mnras/stac1539), *A survey of sodium absorption in ten giant exoplanets with high-resolution transmission spectroscopy*. The authors analyzed HARPS and HARPS-N observations. See sections 3.3, 4 and 5.3 for stellar corrections, Gaussian fits, weighting and natural line-ratio variation.

[source.py](source.py) checks the [v2 paper](https://arxiv.org/abs/2205.01623v2) against SHA-256 `596400f3e84318fe9256acc66e3cd5433c72fb12eb5f6375d87c1d3be194fb98`. PyMuPDF extracts all ten targets and both reductions. We reverse the sign of absorption to report positive depths, in percentage points of continuum flux. The separately printed ratios serve as a rounding consistency check. They use more precision than the printed inputs and are not extra observations. We leave any additional information in these ratios out of the bound. Poppler independently extracts all 80 depth and error values. The [arXiv distribution license](https://arxiv.org/licenses/nonexclusive-distrib/1.0/) does not supply general republication rights. This folder contains original code, derived statistics and synthetic experiments. It omits the source table, PDF and artwork.

[Kipping and Teachey (2016)](https://arxiv.org/abs/1603.08928) proposed lasers that modify transit signatures, including atmospheric features. [Gebek and Oza (2020)](https://arxiv.org/abs/2005.02536) study sodium doublet ratios as diagnostics of atmospheric structure. Langeveld et al. already report the line ratios and compare reductions. The question here is how much selective D2 filling can survive D1 as a control, and how badly the reported Gaussian depths could miss a narrow signal. We make no claim of priority. The [local plan](plan.md), [time](plan.time) and [hash](plan.sha256) document the retrospective design.

## Physical model

In an ideal passive screen with shared covering and a 2 to 1 optical depth ratio, the local depth ratio at matched velocity is

$$
r=\frac{1-\exp(-2\tau)}{1-\exp(-\tau)}=1+\exp(-\tau).
$$

Thus $1\le r\le 2$. Positive sums with the same weights for both lines also obey this relation as an inequality. The approximation assumes comparable atomic velocity profiles and negligible source emission. Independent Gaussian fits with different centroids, line widths and weights need not obey a pointwise constraint. We impose the interval on the passive fitted depths as a modeling assumption and test a relaxed ceiling of 2.1. The lower boundary is also conditional. Stellar residuals, natural resonant emission or different excitation conditions could mimic an inversion.

Let $A>0$ be the underlying D1 depth. Suppose the emitter fills a fraction $f$ of D2 with the same observed shape, from 0 to 1. Then the true measured pair is $(D_2,D_1)=((1-f)rA,A)$. A single observation constrains the product $(1-f)r$, so the passive ratio and filling fraction are intrinsically degenerate. Simultaneous D1 emission, absorption outside transit or changes in the stellar reference invalidate this mapping.

## Paired uncertainty calculation

Write $d_i,s_i$ for the printed depth and quoted error. Assume jointly Gaussian estimates with correct standard errors, rounded to the nearest 0.01 percentage point. We allow rounding half-width $h=0.005$ on each number. Write $b$ for a possible systematic displacement in each line and $m$ for an error multiplier. The baseline sets $b=0,m=1$. For any hypothesized surviving ratio $k\ge0$, the null $D_2\le kD_1$ implies a nonpositive expected contrast before bias. With unknown correlation its standard deviation is bounded above by $m[(s_2+h)+k(s_1+h)]$.

Use $z=\Phi^{-1}(1-0.05/20)=2.80703$ across ten planets and two directions in the primary analysis. A sufficient rejection criterion is

$$
d_2-kd_1>(h+b)(1+k)+zm[(s_2+h)+k(s_1+h)].
$$

Inversion yields a lower endpoint for the surviving ratio,

$$
L=\max\left(0,\frac{d_2-h-b-zm(s_2+h)}{d_1+h+b+zm(s_1+h)}\right).
$$

The upper endpoint on $f$ is $1-L/r_{\max}$ provided $L\le r_{\max}$. If the inequality fails, even the unfilled model would be inconsistent. Reversing the two lines gives a reciprocal lower endpoint. A value above 1 there flags an inversion. The independent-error variant replaces the sum of error terms with their quadrature and solves the inequality numerically.

[screen.py](screen.py) computes both endpoints. The half and three-quarter screens read off the same confidence bound. They add no separate scans of the sample. The nominal Bonferroni guarantee concerns the primary reduction under the assumed error and physical models. Requiring the same rejection from the unweighted reduction can only remove primary rejections. It supplies no independent replication. Alternative error and bias scenarios illustrate sensitivity and have no separate discovery claims. A bound of 1 provides no useful constraint.

[validate.py](validate.py) enumerates the 32 extreme combinations of rounding shifts and limiting correlations at each trial fraction and uses bisection to reproduce the baseline ceilings. At $k=0.5$, the excess over the rejection threshold divided by $1+k$ gives the minimum adverse bias per line needed to lose a rejection. One percentage point equals 10,000 parts per million.

## Simulations and checks

[simulate.py](simulate.py) uses seed 589059 and 100,000 virtual surveys per configuration. Each uses the ten weighted D1 depths as design amplitudes, the two quoted errors as scales and independent noise across planets. We vary the passive ratio, injected fill and within-pair correlation. A stress case increases true noise by half while keeping quoted errors unchanged. We round noisy fitted depths to 0.01 percentage point before testing, retaining negative draws. Common random numbers pair the scenarios. We simulate only the primary screen because the two reductions share observations and their joint errors are unknown.

- `inversion` flags a measured D1 excess beyond the threshold at $k=1$ with line order reversed. A flag under zero fill is a false positive. An actual fill need not cause an inversion.
- `exclude75` tests $D_2>0.5D_1$ with uncertainty. A flag when $f=0.75,r=2$ is a false exclusion at the boundary.
- `any_rate` is the fraction of ten-planet surveys with at least one flag. It differs from recovery for any single planet. With 100,000 trials the largest Monte Carlo standard error for a rate is about 0.16 percentage point.

The simulated unrounded contrast probabilities agree with normal tails within six Monte Carlo standard errors plus a one-count allowance. For independent errors we also sum the Gaussian probability in each D1 rounding cell out to 11 standard deviations and evaluate the D2 tail at its rounding boundary. The resulting [probabilities](analytic.csv) reproduce the rounded simulation rates within the check tolerance. The independent zero-fill, equal-depth model gives an analytic 0.0124% chance of at least one false reversal.

[profiles.py](profiles.py) fits a Gaussian with free depth, center and width to noiseless synthetic absorption minus Gaussian emission. The emission amplitude is relative to the original unit peak. Velocity spans ±10 absorption standard deviations. We vary observed width ratio and offset, use three starting centers, and check that halving the grid spacing changes the fitted fraction by less than 0.00001. The response is specific to uniform weighting and a fixed continuum. Separate [passive controls](passive.csv) fit absorption profiles with Gaussian optical depth and twofold optical-depth scaling across six saturation levels. Their fitted ratios span approximately 1.002 to 1.991. These examples do not prove universal bounds on fitted contrasts.

For an independent test, define a line width and planet velocity before examining new exposures. Inject into individual spectra before reference construction and removal of terrestrial absorption. Compare to off-transit data, nearby stellar lines and residual maps of the rotating star. Repeat any surviving feature in a different transit and instrument.
