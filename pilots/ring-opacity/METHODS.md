# How much area can evade all viewing angles?

## Provenance and scope

The sole measurement input is M. M. Hedman, P. D. Nicholson, M. R. Showalter, R. H. Brown, B. J. Buratti, R. N. Clark, K. Baines and C. Sotin (2011), [The Christiansen Effect in Saturn’s narrow dusty rings and the spectral identification of clumps in the F ring](https://doi.org/10.1016/j.icarus.2011.02.025), [arXiv v2](https://arxiv.org/pdf/1102.5116v2). Credit to those authors and Cassini VIMS for the observations and reduction. The [arXiv record](https://arxiv.org/abs/1102.5116) carries the arXiv nonexclusive distribution license. No permission to redistribute the paper is assumed. This directory contains original analysis, derived results and source references. It omits the PDF, original table and figure artwork.

[Extraction and optimization](belt.py) verify SHA-256 `ab02d00330f9851f36b30015aaf9d1f27fd7dc9bc34aedd31c401e3cafa32f47` before extracting page 39 with Poppler. Use Table 1 from rev 008 through 070, all 36 rows, 2005–2008. Each row gives the star, revolution and direction, elevation B, two minimum transmissions and two peak slant depths. Section 2 and the table footnotes define local normalization outside the 139,000–141,000 km interval. The two bands are roughly 2.87–2.98 and 3.13–3.25 µm. We use neither the weighted color ratio nor the filtered radial integral. These are published summary measurements. The raw radial profiles were not reprocessed.

The [local plan](plan.md) follows source inspection and precedes fitting. Its [digest](plan.sha256) and [time](plan.time) document that choice locally. This is exploratory. Some later rows were visible on inspection. Revs 071 onward do not enter the fits or simulations. Reserve an independent instrument or fresh occultations for validation.

### Prior work

[Socas-Navarro (2018)](https://arxiv.org/abs/1802.07723) explored the transit signatures of artificial satellite belts and confusion with planetary rings. [Colwell et al. (2007)](https://doi.org/10.1016/j.icarus.2007.03.018) examined viewing-angle dependence in natural B-ring structures. Hedman et al. used the infrared opacity dip to identify unusual F-ring particle populations. [Harbison, Nicholson and Hedman (2013 preprint)](https://arxiv.org/abs/1312.2927) discuss forward scattering and diffraction in A- and C-ring occultations. We ask a narrower question. Can *any* axisymmetric mixture of flat surfaces keep a specified area below two-band peak depths at many elevations? No claim of priority follows from this literature check.

## From projected area to a bound

Take a stationary, azimuthally complete belt in the measured window. Require its width to fill at least one resolution element in each channel and crossing, including any broadening due to path length through the vertical extent. The belt is absent from the normalization windows. Assume many small, randomly placed, optically opaque plates with geometric extinction efficiency one, negligible edge thickness, Poisson interception and negligible light scattered back into the beam. The same area per unit ring plane and distribution of normals must hold throughout the sampled belt. These assumptions are deliberately restrictive. A gap, narrow strand, systematic alignment with longitude or different diffraction efficiency changes the constraint.

Let A be summed one-face area divided by local belt footprint. A plate tilted by θ relative to the ring plane has its normal tilted by θ from the pole. For a random azimuth φ its projected area fraction is the absolute dot product with the star direction. Dividing by sin B accounts for the increased column across the plane. The mean slant optical depth per unit area is

$$
K(B,\theta)=E_\phi|\cos\theta+\cot B\sin\theta\cos\phi|.
$$

Write u = cos θ and v = cot B sin θ. The average is u for u ≥ v and otherwise equals

$$
\frac{2}{\pi}\left(\sqrt{v^2-u^2}+u\arcsin(u/v)\right).
$$

Flat plates give K = 1, upright ones give (2/π) cot B and isotropic normals give 1/(2 sin B). The last case is indistinguishable from natural gray particles with normal depth A/2. K is nonincreasing with elevation, so evaluating B at the upper end of the rounding interval weakens the bound. The extra angle stress uses +0.020° in total, motivated by the small pole corrections discussed for low-angle stars in Section 2 of the paper.

For each crossing let T₁ and T₂ be the two minimum transmissions. Take L = max(T₁, T₂) − 0.005 − ε. The first subtraction allows for rounding. The second allows for extra absolute transmission error. We chose ε = 0.02 for the primary scenario. The paper does not establish that tolerance. A resolved belt alone would transmit exp(−∫K dA). Any extra passive dimming can only decrease transmission. Thus both true minima must be at most that belt transmission, even if attained at different radii. The necessary constraint is

$$
\int K(B_i,\theta)\,dA(\theta) \le d_i=-\ln L_i .
$$

A nonpositive L gives no constraint. Five crossings therefore drop out at baseline. If a fraction f of a sample sees the belt and the rest sees unobstructed starlight, replace L by 1 − (1 − L)/f. This also models an unattenuated additive fraction after normalization. The constraints are necessary only. Verifying that a mixture fits them says nothing about matching every radial sample, the detailed spectrum or orbital stability.

## Continuous tilt mixtures

Maximize the sum of nonnegative areas on a 0.02° grid using SciPy HiGHS. Scaling a feasible solution down gives a constructive lower bound on the maximum. For an upper bound, choose nonnegative weights y such that their weighted sum of K is at least one at every tilt. Then the total area cannot exceed the weighted sum of the d values. Since the absolute projection has Lipschitz constant at most 1/sin B per radian, subtract half a mesh spacing in radians times the weighted sum of those constants from the grid minimum. Divide the weights by that corrected minimum. The script adds a small numerical margin. This is a floating-point check with an explicit discretization allowance.

* [Limits](limits.csv) gives the finite sample count, fixed orientation bounds, best sampled single tilt and feasible and upper limits for all mixtures. The 0.005° run brackets the maximum at 0.2765075–0.2765352. [Orientation](orientation.csv) samples the single-tilt curve every 0.5°. [Mixture](mixture.csv) and [certificate](certificate.csv) give the nonzero primary solution and weights, rounded for display.
* [Independent checks](check.py) confirm all 72 pairs of transmission and peak depth agree with T = exp(−τ) after allowing rounding of both quantities. Numerical integration at ten tilts checks the projection formula. The check then bypasses the optimizer for the main result. For δ Virginis ingress 029 and α Trianguli Australis ingress 063 the two caps are −ln(0.335) and −ln(0.795). The weights 0.05429 and 0.94698 give a minimum weighted response above 1.00039 across all tilts, including a 0.0001° grid correction. Their weighted cap is 0.276623. Solving two equations at tilts 2.38° and 90° gives 0.276507 total area to six decimals and satisfies every cap. See [numerical checks](checks.csv).
* [Guard scenarios](guards.csv) use a one-sided normal quantile at 1 − 0.05/72 times an assumed marginal standard deviation, in addition to rounding. A union bound allows dependence if the marginal tail bounds hold. At σ = 0.01 the upper limit is 0.293. At σ = 0.015 a feasible mixture already exceeds 0.315. Neither the marginal errors nor the distribution of errors in radial extrema are known from this table.

## What counts as a false positive?

A false exclusion occurs when a real 0.30 belt fails the all-mixture test. Separately, calling survival a detection can mislabel entirely natural material. The [simulation](simulate.py) tests both mistakes at the observed angles. It uses NumPy seed 22122026 and 100,000 realizations per row of [trials.csv](trials.csv). Generate one effective minimum per channel and crossing, with a flat/upright mix, optional natural gray normal depth n, and belt fraction f. The input transmission is

$$
e^{-n/\sin B}\left(1-f+f e^{-A K_{\rm mix}}\right).
$$

Add either independent Gaussian errors or a single common Gaussian displacement, clip to [0,1] and round to hundredths. Always analyze as fully resolved with ε = 0.02. The simulator omits radial selection, intrinsic clumps, different channel colors and instrumental correlations beyond the two extreme cases. It is a stress test. The 80/20 mix approximates the least constrained observed design and was chosen after fitting.

At each elevation keep the strictest cap. To bound rejection rates efficiently, try valid single and paired dual certificates and feasible mixtures of flat and upright panels. Refine uncertain cases with the same linear program, retaining additional valid inequalities and feasible mixtures for reuse across trials. The pool stops growing at 300 extra certificates or designs. Every trial is judged against its own caps. The lower rate counts proven exclusions. The upper rate adds all undecided cases. Neither rate includes sampling uncertainty. The largest binomial standard error per endpoint is 0.16 percentage points. At n = 0.15 and A = 0, 98.384–98.830% of the natural-only simulations survive the 0.30 test. With σ = 0.01, A = 0.30, 20% upright area and only 90% resolution, assuming full resolution leads to false rejection in every trial tested. This sensitivity makes a resolution audit essential.

[Reproduce](README.md#reproduce) · [Chart code](plot.py) · [File checksums](MANIFEST.sha256)
