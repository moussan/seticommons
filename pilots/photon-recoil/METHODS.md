# Testing all three acceleration components

## Source and scope

[D. Z. Seligman et al. (2023), *Dark Comets? Unexpectedly Large Nongravitational Accelerations on a Sample of Small Asteroids*](https://arxiv.org/abs/2212.08115v2), [Table 1 on page 20](https://arxiv.org/pdf/2212.08115v2#page=20), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We transformed the authors' orbital coefficients and radius estimates into area requirements, force budgets and synthetic design tests. This folder contains our own code, calculations and graphic. No source paper or original figures are bundled.

[data.py](data.py) checks PDF SHA-256 `58f0ba8fbd261a495c3aef41f691e4af57a273e38a5c628c4d52a30837a7bb7a`. The only measurement input is this table. PyMuPDF and Poppler independently yield the same seven names, reference radii, 21 coefficients, 21 errors and printed precisions. We use every row, including the comparison object 2003 RM. We treat the older fit as a fixed experiment and do not assign a present-day classification to any object.

The fits use an inverse-square heliocentric distance law with constant radial, transverse and normal coefficients. We ask whether a device following the Sun in this orbital frame could reproduce the entire fitted vector. A fitted coefficient need not equal a true instantaneous acceleration if the force law is wrong. We do not refit orbits, model thermal lag or treat the spin and attitude control needed to sustain a direction. We assume parallel sunlight, neglect terms of order speed divided by light speed and allow unused area. The reference sphere specifies mass and area scales. It is not an additional illuminated object in the calculation.

## Momentum budget

Use [JPL units](https://ssd.jpl.nasa.gov/astro_par.html) and [IAU nominal irradiance](https://arxiv.org/abs/1605.09788). Each printed acceleration unit is $10^{-10}$ au/day² or $2.00400097\times10^{-9}$ m/s². At 1 au the pressure scale $P=1361/c$ is about $4.540\times10^{-6}$ N/m². In the following equations acceleration is in SI units. Write $r$ for outward radial acceleration and $u=\sqrt{a_T^2+a_N^2}$ for the magnitude of the other two components. For an area per mass $S$, put $B=PS$.

**Ideal redirector.** Incident momentum per second per mass points away from the Sun with magnitude $B$. The magnitude of the outgoing momentum cannot exceed $B$ if the object expels no mass and has no other power or energy storage. The acceleration must lie in a ball,

$$
(r-B)^2+u^2\le B^2.
$$

The boundary corresponds to a perfectly collimated outgoing beam with no losses. We grant full direction control as a kinematic upper envelope without claiming an optical design that realizes it. For $r>0$ the smallest budget is

$$
B_{\rm redirect}=\frac{r^2+u^2}{2r}.
$$

**Flat mirror.** For a tilt $\theta$ between the mirror normal and the radial direction, put $t=\cos\theta$. Projection of area and reflection of momentum give acceleration $2Bt^2$ along the normal, with radial part $2Bt^3$ and side part $2Bt^2\sqrt{1-t^2}$. The largest side part is $4B/(3\sqrt{3})$. For the required direction $t=r/\sqrt{r^2+u^2}$,

$$
B_{\rm flat}=\frac{(r^2+u^2)^{3/2}}{2r^2}.
$$

For both geometries, zero cost is possible for the zero vector. Inward forces or purely sideways nonzero forces cannot be supplied by any finite area. The two budgets are convex in the vector for positive $r$. Each is $r/2$ times a convex function of the sideways vector divided by $r$, either $1+\|v\|^2$ or $(1+\|v\|^2)^{3/2}$. Time sharing between attitudes at fixed illumination cannot beat the minimum for a specified average vector. This statement does not extend to a fit that weights orbital phases differently.

## Uncertainty and verification

For each coefficient with printed value $y$, formal error $s$ and half last digits $h_y,h_s$, allow

$$
y\ \pm\ \left[h_y+z(s+h_s)\right],\qquad z=\Phi^{-1}(1-0.05/42)=3.0380743.
$$

For correctly calibrated Gaussian marginal estimates of a fixed sample this box covers all 21 true coefficients with probability at least 95% by the union bound. Unknown correlations do not invalidate that calculation. Conditioning on selection for unusual motion, force-model errors and uncertainty in physical size and mass fall outside the guarantee. For that reason the area results are conditional stress tests. All devices and budgets use the same box.

Both costs increase with $u$ at fixed positive $r$. [recoil.py](recoil.py) chooses each sideways coefficient closest to zero, then clips the optimum $r=u$ for ideal redirection or $r=\sqrt{2}u$ for a mirror to the available nonnegative radial interval. Divide by $P$ for area per mass and by $3/(4\rho R)$ for the disk multiple. The limit scales linearly with both bulk density $\rho$ and reference radius $R$. We treat printed radii as scenario values, with no statistical confidence attached.

[forward.py](forward.py) instead increases the budget until a force envelope intersects the box. It uses the radial chord of the momentum ball or solves the two mirror tilt roots at the required sideways force. It checks the reconstructed acceleration and agrees with the optimized minima to within $10^{-10}$ in table acceleration units. It also finds the radial interval that still works with at most one disk, after accounting for the original radial range.

For an extra ideal jet, the minimum additional acceleration is the distance from the box to the one-disk momentum ball. Multiply by mass and divide by 500 m/s to illustrate the smallest directed flow at that chosen speed. The distinct [outflow table](outflow.csv) uses the full central sideways requirement and reports the corresponding kinetic energy per second divided by incident sunlight power. It ignores heating, latent heat, jet geometry and volatile inventory.

## Simulation design

[calibrate.py](calibrate.py) generates independent Gaussian estimates for seven synthetic objects with the source error scales. In each experiment a one-disk device supplies its largest sideways acceleration along one selected axis and the associated radial component. The null has no extra acceleration. Alternatives add 25%, 100% or 200% of the maximum sideways acceleration on that axis at fixed radial acceleration. We round to the article's printed resolution, retain the formal error scales and apply the same box test. The code verifies that no covered, feasible vector is rejected.

We use seed 221208, 100,000 trials per configuration and common noise across scenarios. The stress case scales true noise by 1.5. `family_rate` counts surveys with any rejection. `average_recovery` averages rejection fractions over seven objects. The largest binomial Monte Carlo standard error for one survey rate is about 0.16 percentage point. These are estimator experiments. They do not capture orbit fitting, correlated astrometry, sample selection or the frequency of natural alternatives.

## What this adds

Seligman et al. already compared measured accelerations with radiation pressure and discussed the difficulty of generating out-of-plane motion. [SETI Commons C-00065](https://seticommons.org/contributions/65) estimates area per mass from radial acceleration and uses the normal component as a control. Here the normal and transverse components are part of the predicted **signal**. The question is whether one angular redistribution of a limited photon budget can supply the whole fitted vector. We compare two geometries and derive a measurable radial condition. We make no priority claim.

For related physical models see [perfectly reflecting sails](https://arxiv.org/abs/0903.3212) and [seasonally varying outgassing](https://arxiv.org/abs/2310.02733). A passing fit is shared by many mechanisms. A failure only challenges the stipulated photon model and mass budget. The [plan](plan.md), its [local timestamp](plan.time) and [digest](plan.sha256) document the design after reading the table. The forward radial interval and mixed photon-plus-jet calculations extend the initial plan.
