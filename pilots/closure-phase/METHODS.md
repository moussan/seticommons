# One snapshot of a flux-balanced occultation

## What is being tested

[Kipping and Teachey](https://arxiv.org/abs/1603.08928) proposed filling in the photometric signature of a transit. [Transit interferometry](https://arxiv.org/abs/0804.2674), [closure phase near a visibility null](https://arxiv.org/abs/0902.2661), [sensitivity to companions](https://arxiv.org/abs/1204.3721) and [CANDID](https://arxiv.org/abs/1505.02715) supply the observational context. Kervella et al. already searched for additional light and spots around these stars. Their search used different nights and a different statistic.

Here we couple two spatial components through exact equality of removed and returned flux in each channel. We ask whether any direction on a specified ring conceals the pair and how often a single ordinary feature mimics that pair. We make no priority claim. No total flux dip or spectrum of a candidate device is required or inferred.

The [analysis plan](plan.md) was written after inspection of metadata, uncertainties, baselines and related papers, before reading the selected squared visibilities and phases. The [local timestamp](plan.time) and [hash](plan.sha256) have no independent certification. The minimum-visibility masks, red-channel subset, central return source, alternate separation tests and triangle omissions are follow-ups after seeing residuals.

## Data and permission

* P. Kervella, L. Bigot, A. Gallenne and F. Thévenin, [The radii and limb darkenings of Alpha Centauri A and B](https://arxiv.org/abs/1610.06185), A&A 597, A137 (2017). The associated CDS catalogue is J/A+A/597/A137. Based on observations made with ESO Telescopes at the La Silla Paranal Observatory. The paper credits programmes 096.D-0299(A) and 097.D-0350(A, B, C). We use one May 2016 PIONIER observation. [ESO credit guidance](https://archive.eso.org/cms/publication-acknowledgment.html).
* The exact input is the [OITOOLS.jl example](https://github.com/fabienbaron/OITOOLS.jl/blob/cea9c7f53b26f6c0588e468ef9057fd06995d4e8/demos/data/AlphaCenA.oifits) maintained by Fabien Baron and collaborators. We checked its [data notes](https://github.com/fabienbaron/OITOOLS.jl/blob/cea9c7f53b26f6c0588e468ef9057fd06995d4e8/demos/data/README.md) and [repository licence](https://github.com/fabienbaron/OITOOLS.jl/blob/cea9c7f53b26f6c0588e468ef9057fd06995d4e8/LICENSE.md). We do not assume the software licence covers all observing data. No third-party data files, source code, figures or tables are distributed here. The scripts retrieve the public file from its source and publish derived diagnostics only.
* Input SHA-256 is `14b3e5ef83e99090f64f6d442f076e70cfab83c15564147273ed413b6a07db7a`. Use zero-based HDUs 3, 8 and 13 for wavelengths, squared visibility and triple-product phase. [model.py](model.py) checks the common instrument, MJD 57536.09541939, flags, station ordering and closure of the spatial frequency triangles. The MJD and file date correspond to 28 May UTC, the observing night of 27 May in Chile. The six projected lengths span 56.0 to 128.4 m. Six channels from 1.517 to 1.761 μm are each about 48 nm wide.
* Other measurement dates and Alpha Cen B are reserved. The original stellar fit used a broader data set, so it supplies a shared model input. Any later independent validation must avoid reusing a fit to its own test data.

## Forward calculation

Set the radius $R=4.251$ milliarcseconds and the limb exponent $\alpha=0.1404$ from Kervella et al. Table 3. Define $r$ in units of $R$, $\nu=1+\alpha/2$, and $x=2\pi R|\mathbf B|/\lambda$ with $R$ converted to radians. Intensity is proportional to $(1-r^2)^{\alpha/2}$. The unobscured normalized complex visibility is real,

$$
V_\star(x)=\Gamma(1+\nu)(2/x)^\nu J_\nu(x).
$$

A black circle centered on the disk with radius $\sqrt{1-(1-f)^{1/\nu}}$ removes fraction $f$. For $f=0.01$ its radius is about 0.0967 stellar radii. Its missing Fourier amplitude is

$$
D(x)=\int_0^f J_0\left(x\sqrt{1-(1-u)^{1/\nu}}\right)\,du .
$$

We use 16-point Gauss–Legendre integration in enclosed flux $u$. The replacement source is unresolved, fixed during the observation and mutually incoherent with starlight. Its position is $\mathbf s=1.5R(\sin\theta,\cos\theta)$ in the baseline coordinate system, with angle measured from positive V toward positive U. The model is

$$
V(\mathbf B)=V_\star(x)-D(x)+f\exp(-2\pi i\mathbf B\cdot\mathbf s/\lambda).
$$

At zero baseline the two terms cancel exactly. At nonzero baselines the off-center term can have a large imaginary part relative to a faint stellar fringe. This geometric test assumes exact broadband compensation. It does not address transmitter power, source coherence within a narrow line, motion during an exposure or off-center transits.

Average complex visibility over a rectangular channel with nine quadrature nodes. Predict the squared modulus and the angle of $\bar V_{ij}\bar V_{jk}\bar V_{ik}^*$. Use residuals wrapped into $[-180,180)$ degrees. As a stress test average power and complex triple products before taking the phase instead. These simple passband approximations do not reproduce every step of the observatory pipeline.

The file supplies no conclusive record of whether the published wavelength multiplier has already been applied. Use wavelengths as stored first. Repeat with factors 1.00069, 1.00481 and 1.00893 from the paper's Eq. 1 and its quoted uncertainty. The angular size and wavelength enter as a ratio. We do not add a second independent copy of the same scale uncertainty. We vary the limb exponent by ±0.010 separately and in combination.

## Decision rule and calibration warning

For each squared visibility and phase, combine the reported error with an assumed additional error in quadrature. Use 0.00025 absolute squared visibility and 1 degree respectively, then double the additions. These are sensitivity assumptions, not fitted instrumental calibration. [scan.py](scan.py) computes the largest absolute standardized residual at each direction. Reject a particular direction if that maximum exceeds $\Phi^{-1}(1-0.05/120)=3.34148$. The two-sided Bonferroni bound for 60 values needs valid marginal Gaussian errors but does not require independent triangles. A model of unknown angle fails only if every angle fails. For a true member of that family, rejecting every angle requires rejecting the true angle. No search for a positive detection is calibrated by this argument.

The full star model fails on seven phases. The largest discrepancy occurs for triangle 5–6–7 in the shortest wavelength channel, where the weakest predicted baseline amplitude is only about 0.0044. Near a zero of real visibility, a sign change flips the reference phase by 180 degrees. A small calibration shift or asymmetric flux can then be important. We cannot tell from this single file which effect dominates. A large standardized residual here should not be interpreted as a Gaussian discovery significance.

The exploratory mask preserves every squared visibility and requires predicted unobscured amplitude above 0.02 on each of a triangle's sides. This is twice the replacement flux. Freeze that mask at the nominal disk, use it unchanged in stress tests and retain the 60-value cutoff. Testing several masks after seeing the data makes this a diagnostic, not a confirmatory confidence limit. The 0.01 mask still fails on the reference. At 0.015, 0.020, 0.025, 0.030 and 0.040, the reference passes and every 1% direction fails. See [baseline.csv](baseline.csv) and [tests.csv](tests.csv).

## Checking the angular gaps

The 3,600 grid centers are 0.1° apart. Each represents a cell of half-width $h=\pi/3600$ radians. Since the point-source phasor changes at a rate bounded by its spatial frequency, its channel-averaged complex change within a cell is no greater than $b=f(1.5)\langle x\rangle h$ for the paired geometry. Use the actual radius and total flux normalization for control models.

For complex visibility $m$ at the center, squared visibility changes by at most $b(2|m|+b)$. The corresponding phase change is at most $\arcsin(b/|m|)$ if $b<|m|$, otherwise allow 180°. Sum the three angular bounds, capped at 180°. Subtract each bound from the absolute residual, floor at zero and divide by the assumed error. The maximum of these lower bounds can rule out a whole cell. The minimum over cells is the reported lower bound. This bounds angular discretization within the adopted quadrature model. Rows for alternate power averaging use grid centers only.

[validate.py](validate.py) also integrates intensity directly with adaptive quadrature over direction cosine and wavelength. For four angles the largest differences were below $3\times10^{-16}$ in squared visibility and $5\times10^{-12}$ degrees in phase. Model phases obey the four-triangle closure identity. Doubling the number of grid centers and using 17 wavelength nodes leaves the best restricted score at 7.63. [Numerical checks](validation.csv) · [Combined stresses and triangle omissions](stress.csv).

## Synthetic controls and what to test next

[injections.py](injections.py) uses seed 250528 and 4,096 directions sampled uniformly with replacement from the same 3,600 angles searched. The same noise draws are reused across competing scenarios at a given contrast and correlation setting. Errors are independent normals or have within-row channel correlation 0.5 through a shared normal term. Neither prescription is an empirical interferometric covariance. The four triangles are physically related. The simulation does not reconstruct all their correlations.

A companion adds an unresolved source of flux $f$ at 1.5 radii and divides by $1+f$. A dark spot subtracts an unresolved contribution at 0.65 radii and divides by $1-f$. That spot is a small-feature approximation. A finite spot, granulation or multiple sources could change the confusion rates. The shadow-only comparison removes the actual extended central patch and renormalizes. A central point returning 1% is also tested and passes at doubled floors. Its angular parameter has no effect.

For each mock observation require the symmetric model to fail and some paired template of the specified contrast to pass. A Chebyshev-distance search uses the 47 retained error-scaled values in coordinates relative to the reference star. The code checks that the simulated phase differences do not cross the wrapping boundary. The known contrast and shared angle grid favor recovery. These trials answer a controlled discrimination question rather than estimating a discovery rate. No inference combines the different contrasts as independent discoveries.

**Reserved test.** Before looking at a new epoch, fix a mask from independent stellar parameters and a covariance model from calibrators. Require a joint fit across exposures to one transit trajectory and a specified source displacement, then compare with finite starspots and companions allowed their own contrasts and positions. Use simultaneous photometry to check flux replacement. The current snapshot alone cannot demonstrate it. Leave the other epochs and Alpha Cen B untouched for that work.

[Angle diagnostics](angles.csv) show every fifth center for display. [Contrast diagnostics](contrast.csv) and [injection counts](injections.csv) feed [plot.py](plot.py). The complete grid and cell tests can be regenerated with [scan.py](scan.py).
