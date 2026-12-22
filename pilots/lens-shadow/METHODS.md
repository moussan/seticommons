# Methods and evidence

## What is new in this pilot?

[Agol](https://arxiv.org/abs/astro-ph/0207228) treats gravitational lensing with occultation. [Bailey](https://arxiv.org/abs/2608.24009) explores how disks around lenses can affect survey light curves. [SETI Commons C-00114](https://seticommons.org/contributions/114) proposes timing six dips from partial rings that successively shade two images. That test and its reserved OGLE fields remain separate.

Here the input is the **presence and position of one resolved image**. Each detection removes a set of orientations of a continuous opaque structure. We ask how much of this exclusion would survive a spurious detection or uncertain image position. A search of related papers and 100 public Commons records motivated this distinction. It cannot establish priority. This is a retrospective case study of a known successful alignment. The [design note](plan.md) was written after reading the article and before computing ray distances. Its [local timestamp](plan.time) and [digest](plan.sha256) are bookkeeping, with no external preregistration.

## Inputs and credit

The only observational input is [McGill et al. (2023), MNRAS, doi:10.1093/mnras/stac3532](https://doi.org/10.1093/mnras/stac3532), [arXiv v2](https://arxiv.org/abs/2206.01814v2). Credit the authors, NASA/ESA Hubble Space Telescope WFC3 F814W programs 15705, 15961 and 16251 (PI K. C. Sahu), and ESA Gaia EDR3 and its Data Processing and Analysis Consortium. Lens and source identifiers are 5332606522595645952 and 5332606350796955904, respectively. We use the published analysis of the 2019–20 event. No new Hubble image reduction or Gaia archive query was performed.

The [article distribution license](https://arxiv.org/licenses/nonexclusive-distrib/1.0/) grants distribution rights to arXiv. We have not assumed permission to mirror the article or its figures. This directory contains original analysis, computed summaries and a new drawing. It omits the PDF, original graphics, per-exposure vertex lists and archive files. Run [rays.py](rays.py) through [shadow.py](shadow.py) to obtain the source from arXiv and check its SHA-256 digest. The extraction depends on the v2 vector layout and pinned PyMuPDF version. If validation fails, inspect the source version before interpreting any result.

## Recovering the sightlines

1. [Table 1 and section 2.1](https://arxiv.org/pdf/2206.01814v2#page=4) give the observations. Omit epoch 4 because the authors rejected it after problems separating the background source from glare. Epoch 7 used only pixels unaffected by charge bleed. Include it, then remove it in a separate analysis. The statistical unit here is an epoch. The 81 plotted marks share measurement errors within epochs.
2. [Figure 5](https://arxiv.org/pdf/2206.01814v2#page=7) plots west and north coordinates against time. Use three labelled ticks in each panel for scale. Identify Hubble points by the epoch colors in the legend. Read symbol centers from their bounds, except for the pentagons where we average vertices. Check the order, epoch counts and agreement of dates between panels. Use the dashed Gaia prediction to recover the additive offset on each axis. Its inferred offsets vary by less than 0.001 mas across the drawn curve. This measures the consistency of the drawing coordinates only.
3. Adopt the [Gaia prior means in equations 2 and 4](https://arxiv.org/pdf/2206.01814v2#page=6). Propagate from 2016.0 in Julian years. Add annual parallax from ERFA `epv00` Earth barycentric positions projected onto east and minus north for the west and north offsets. Use the paper's reference direction (176.46045340°, −64.84488414°). Ignore the small difference between Earth and Hubble viewpoints and fine time-scale conversions. Subtract the lens position at each plotted time, then take coordinate medians within each epoch. Divide by 215.67527 mas per au. The maximum deviation of an individual point from its epoch median ranges from 0.67 to 6.99 mas. A median need not be a measured point. Replacing each median by its closest actual mark changes the main fraction by 0.0011 percentage points.
4. The authors resolve the bright major image from the foreground star ([equation 1](https://arxiv.org/pdf/2206.01814v2#page=3)). Do not add another deflection to the plotted image. As a cross-check, for unlensed source minus lens vector $b$ compute the predicted image vector $b(1+\sqrt{1+4\theta_E^2/|b|^2})/2$. With $\theta_E=31.4$ mas from section 5.2 this agrees to within 1.88 mas at all epochs. The angular scale is fitted to the same event, so this is a consistency check. We also try 29.2 mas, the white-noise fit of 34.2 mas and zero bending. The prior trajectory reaches 396.879 mas at 2019.86430, close to the paper's posterior 396.65 mas at 2019.86422. No measurement is imputed there.
5. **Timing ambiguity.** Epoch 8 reads 2020.33694, about 3 May, from both time panels. Table 1 says 5 May. The other seven epoch medians lie within half a day of table noon. We have not resolved the discrepancy against raw exposure headers. The measured epoch 8 ray at 5.005 au lies close to the 5 au edge. The point-lens model gives 5.003 au at the plot time and 5.025 au at table noon. With all eight times replaced by table noon, the model's 3 au exclusion changes from 67.1751% to 67.1752%. [Reconstruction](sightlines.csv) and [variants](checks.csv) retain both comparisons.

## Projection and robustness

Assume a thin circular annulus centered on the lens with inner radius 0.1 au, fixed orientation, negligible gravitational influence, a sharp edge at $R$ and zero transmission in F814W. Treat the incident source as a point, use the lens plane for the projected crossing and neglect scattering, diffraction, re-emission and redirected light. A detection is assumed to be genuine direct light from the major image. Finite thickness, changing structure, a source extended across an edge or a significant contribution from other light can invalidate the interpretation. The inner opening is much smaller than all ray distances, even allowing for the error budget. Inclination can only increase their deprojected distances.

For a trial projected major axis at angle $\psi$ from west toward north, rotate each ray to parallel and transverse coordinates $x,y$. Set $\mu=\cos i$ where $i=0$ is face-on. The deprojected radius is $\rho=\sqrt{x^2+y^2/\mu^2}$. A detection contradicts the disk when $\rho\le R$. The edge-on limit has measure zero.

For the guarded calculation allow any displacement of length at most $d=10/215.67527$ au. Deprojection stretches that displacement by at most $1/\mu$. Require $\rho+d/\mu\le R$ for a guaranteed contradiction. This is sufficient and can miss some robust intersections. The 10 mas is a deliberate stress test, larger than the within-epoch offsets. It is no formal confidence region for the data.

Solving the inequality gives a minimum cosine for each sightline, with $h=R^2-x^2$,

$$
\mu_*=\frac{R d+\sqrt{x^2 d^2+h y^2}}{h}.
$$

A ray farther than $R-d$ cannot guarantee an intersection. Assign it threshold 1 for integration. For a given angle the smallest threshold sets the onset of one hit, and the second smallest sets the onset of two. Two hits guarantee a remaining contradiction after losing any one epoch. Actual removal of a *specific* epoch answers a different question. These rules assume a stationary common geometry over all observations.

For isotropic poles, $\mu$ and $\psi$ are uniform on [0,1] and [0,π). Average one minus the chosen threshold over 131,072 midpoint angles. The first gap is the arccosine of the largest such threshold, the limiting tilt where an unblocked position angle first becomes possible. Halving the grid changes the main coverage fractions by less than $10^{-7}$ and the first-gap angles by less than 0.003°. Values of zero for first gap indicate no constraint. The [tilt curves](tilt.csv) hold inclination fixed and average over position angles only.

An independent numerical route in [validate.py](validate.py) holds cosine fixed. For a ray of projected length $r$, the half-width of the blocked angle interval is

$$
\arcsin \min\left(1,\frac{\mu}{\sqrt{1-\mu^2}}\sqrt{((R-d/\mu)/r)^2-1}\right)
$$

when $R-d/\mu>r$, and zero otherwise. Merge intervals modulo π and integrate their union with 2,048 Gauss–Legendre nodes. The largest absolute difference between the two methods is below $2\times10^{-7}$ across [all eight cases](validation.csv). Numerical agreement does not calibrate the physical model.

## False exclusions and missed blockages

Use NumPy's default generator, seed 37195. Draw 200,000 isotropic orientations and treat the reconstructed positions as truth for this simulation. Count how often a disk would block a ray by direct forward projection. Perturb the positions with independent Gaussian coordinate errors of 1, 3 or 10 mas, either fresh each epoch or shared by all eight epochs. Compare noisy and true decisions for the same orientation. The [false veto rate](noise.csv) divides by true clear cases. The missed fraction divides by true blocked cases. Sensitivity is one minus the latter. Zero errors in a finite trial set cannot guarantee zero risk. Gaussian noise can exceed the guard.

There is a separate risk that a fitted source is actually residual glare. If a blocked epoch can yield a convincing false image with probability $q$, a disk with $k$ blocked epochs passes all of them with probability $q^k$ under independence, assuming clear epochs always succeed. With $q=0.05$, the [simulated hit counts](multiplicity.csv) imply a [false pass rate](artifacts.csv) of 1.19% among blocked 3 au orientations. If one common artifact accounts for all affected epochs together, this rises to 5%. These are hypothetical rates. Measuring them requires image-level injection tests. Detection was part of the selection of this event, precluding an occurrence-rate estimate from these numbers.

Only this alignment enters the pilot. Other lenses, later observations and earlier study holdouts remain outside it.
