# Wide-companion confinement and the limits of a speed test

## Prior work and scope

[Caplan (2019)](https://doi.org/10.1016/j.actaastro.2019.08.027) analyzes radiation and mass-flow engines. [C-00066](https://seticommons.org/contributions/66) addresses direct detectability of photon thrust. [C-00141](https://seticommons.org/contributions/141) studies how binary motion mimics constant thrust. The [wide-binary Commons question](https://seticommons.org/problems/h-stars-wide-binary-escape-and-twins) explicitly proposes excess relative speed as a sign of possible differential acceleration. The general idea of looking at wide binaries already exists.

Our narrower question asks which fixed directions permit indefinite confinement at a measured orbital phase, then measures how often the complementary escaping population would pass an instantaneous speed cut. This is a single-system calculation. We did not run the proposed Gaia survey or its twin-star test. The dynamics is the classical Stark problem. [Belyaev & Rafikov (2010), Appendix B](https://arxiv.org/abs/1009.1879v1) give an equivalent cubic ejection criterion for dust grains and credit earlier work. We use a shifted variable, derive bounds applicable to all directions and apply them to the two Centauri estimates. We make no priority claim.

The [design](plan.md) was recorded locally after reading the data and before evaluating the model. [Time](plan.time) and [hash](plan.sha256) document that record without independent authentication. The mixed-state comparison, stress on the two extreme guarantees and synthetic speed screens are exploratory additions.

## Inputs

* **K17** uses P. Kervella, F. Thévenin & C. Lovis, [Proxima’s orbit around Alpha Centauri](https://arxiv.org/abs/1611.03495v3). We used the final column of Table B.1, Proxima minus the AB barycenter, in the Galactic frame. [orbit.py](orbit.py) stores position in pc, velocity in km/s, then total mass in solar units from the paragraph at Eq. 2. ERR holds the corresponding marginal error scales. Use the published differences directly to avoid subtracting rounded numbers. The reconstructed speed, separation and escape speed agree with the paper to within 1 m/s, 1 au and 1 m/s respectively.
* **A21** uses R. Akeson et al., [Precision Millimeter Astrometry of the α Centauri AB System](https://arxiv.org/abs/2104.10086v2), Tables 8 and 10 and §3.4. Add the two fitted masses to the K17 Proxima mass (Table 1). With semimajor axis 8,200 au, eccentricity 0.497 and periastron 278 kyr in the future on a 511 kyr orbit, solve $D-e\sin D=-2\pi(278/511)$ for eccentric anomaly. Write $d=1-e\cos D$. Then $R=ad$, $h=e\sin D/\sqrt d$ and $k=\sqrt{(1-e^2)/d}$ in the units below. Only the dimensionless phase uses the tabulated period. These rounded central elements need not describe a joint best fit. The resulting 280.1 and 553.8 m/s reproduce the paper's relative and escape speeds to within 1 m/s. A21 draws on earlier spectroscopy. It is a sensitivity check on K17.
* Use 149,597,870,700 m per au, 648,000/π au per pc, a Julian year and [IAU 2015 B3](https://arxiv.org/abs/1605.09788) nominal solar mass parameter. Source papers remain with their publishers and authors. We transcribed only individual numerical facts needed for the calculation and provide our own code, prose, graphic and outputs. No source paper, table image, catalogue or third-party software is republished. See the [Copyright Office on facts and expression](https://www.copyright.gov/help/faq/faq-protect.html).

## Relative dynamics

Let $\mu=G(M_A+M_B+M_C)$ and $R$ be the initial separation. Use units $R,\sqrt{\mu/R},\sqrt{R^3/\mu}$ for length, speed and time. In a nonrotating frame attached to AB, the relative acceleration due to propulsion points opposite the AB push. Its unit direction is $\mathbf n=(x,y,z)$. The initial relative vector is $(1,0,0)$ with velocity $(h,k,0)$, radial then transverse. Write $g=\mu/R^2$, $f=A/g$ and $E_0=(h^2+k^2)/2-1$.

$$
\ddot{\mathbf r}=-\mathbf r/r^3+f\mathbf n,\qquad
E=E_0-fx,\qquad m=(\mathbf r\times\dot{\mathbf r})\cdot\mathbf n=kz .
$$

Here $r$ is the length of the relative vector. Uniform external acceleration shared by all components cancels. The target $A=3\times10^{-11}$ m/s² would add 947 m/s of free drift in one million years. It is a hypothetical high-thrust case. For comparison, even fully directed emission at the Sun's luminosity acting on one solar mass gives only about $6.4\times10^{-13}$ m/s² from $L/(Mc)$. The calculation assumes a force and does not demonstrate that a device can supply it.

### Test for a forbidden interval

Use parabolic coordinates $u=r+\mathbf n\cdot\mathbf r$ and $w=r-\mathbf n\cdot\mathbf r$, with $dt=r\,ds$. Separating energy gives

$$
(du/ds)^2=P(u)=fu^3+2Eu^2+2Cu-m^2 .
$$

At $u_0=1+x$, the derivative is $h(1+x)+ky$. This fixes $2C=[(du/ds)_0^2+m^2]/u_0-2Eu_0-fu_0^2$ away from the coordinate pole. The complementary cubic for $w$ has leading coefficient $-f$ and bounds that coordinate for positive thrust. To avoid division near the pole, [orbit.py](orbit.py) instead expands in $t'=u-u_0$.

$$
P(u_0+t')=f t'^3+b t'^2+c t'+d_0
$$

$$
b=2E_0+f(3+x),\qquad
c=2[(f-1+h^2)(1+x)+k^2+hky],\qquad
d_0=[h(1+x)+ky]^2 .
$$

A negative interval ahead blocks escape. Test $b^2-3fc>0$ and evaluate the cubic at its minimum $t'=(\sqrt{b^2-3fc}-b)/(3f)$. Confinement requires a positive location and a negative minimum. At zero thrust use $E_0<0$. This classifies generic regular orbits. Exact collisions, axial degeneracies, double roots and exceptional trajectories on separatrices require separate treatment and have zero weight under isotropic sampling. A point-mass orbit can be confined yet pass dangerously near AB.

### Two conservative bounds for initially bound states

* The potential along the acceleration axis has a saddle at $1/\sqrt f$ with energy $-2\sqrt f$. If $f<1$ and even the largest possible initial energy $E_0+f$ is below that level, no trajectory can cross the sphere through the saddle. Hence $f<(\sqrt{1-E_0}-1)^2$ suffices for confinement. An open saddle alone does not prove escape.
* At $f=-E_0$, $b=-E_0(1+x)\ge0$ and $c=h^2+k^2+(h^2-k^2)x+2hky\ge0$ by Cauchy–Schwarz. Both coefficients are nondecreasing in $f$. Thus for $f>-E_0$ no forbidden interval ahead can exist. This bound concerns eventual loss under continued acceleration.
* For every positive $t'$, the polynomial increases with $f$ since the derivative is $t'^3+(3+x)t'^2+2(1+x)t'$. Thus a lost confinement interval cannot return with stronger acceleration. This justifies bisection for the half-sphere threshold.

## Numerical experiment and validation

[run.py](run.py) maps two scrambled Sobol dimensions to uniform direction cosine and azimuth. Eight [scrambles](scrambles.csv) of 65,536 directions give the range of the quadrature estimates. At the target, K17 spans 46.291–46.327% and A21 spans 54.045–54.073%. These ranges measure numerical variation. They do not include uncertainty in the data. The [scan](scan.csv) counts shortcut errors as fractions of all directions. At the target, the shortcut that treats every open saddle as escape falsely rejects all confined directions. The opposite shortcut, assuming confinement whenever thrust is weaker than local gravity, misses every escape.

For K17, perturb each observed component and the mass independently with Gaussian draws at one and two times the quoted scales. The same 4,096 directions in Galactic space are rotated into each perturbed orbital frame. Treat the nominal model as reference. At the original scales 15.9% of nominally confined directions are misclassified as escaping and 88.3% of nominal escapes are recovered on average. These are conditional rates, unlike the shortcut fractions. The [stress test](stress.csv) deliberately omits unreported cross-covariances and shared calibration offsets. Its quantiles are neither confidence limits nor posterior probabilities. [scales.py](scales.py) reuses those draws and separately swaps the gravity and velocity scales.

[verify.py](verify.py) computes [roots](roots.csv) in the unshifted coordinate for six strengths per fit. All 12,288 classifications agree. It also integrates the Cartesian equation directly with DOP853 at two relative tolerances, $2\times10^{-10}$ and $2\times10^{-12}$. The [384 trajectories](paths.csv) use Sobol seed 918, 64 directions per fit and strength. The escape stop requires $q=\mathbf n\cdot\mathbf r>1/\sqrt f$ with outward axial velocity. Beyond that surface $\ddot q=f-q/r^3\ge f-1/q^2>0$. The code locates the onset of this region. Stop instead at 200 au to censor close encounters or at one million years. A timeout leaves the finite-time test undecided.

At the target 28 of 35 predicted K17 escapes and 26 of 27 A21 escapes reach the axial criterion by the deadline. No analytically confined orbit triggers it. One confined trajectory per fit hits the 200 au stop. The two integration tolerances give identical stop classes, with event times differing by under 0.004 years. The maximum absolute dimensionless energy drift at the tighter tolerance is below $2.2\times10^{-10}$. See [checks](checks.csv).

## Snapshot follow-up

[visibility.py](visibility.py) integrates through the saddle, stopping only at the close-encounter boundary or one million years. It keeps epochs with true separation under 1 pc. A positive 3D flag means $v^2 r>2$ in scaled units. For an ideal distant observer along direction $\ell$, project both vectors perpendicular to the same line of sight and require $v_\perp^2 r_\perp>2$. This is an instantaneous unforced escape-speed screen. The reference label is eventual escape with the force left on. Both questions are meaningful and their answers can differ.

[aggregate.py](aggregate.py) pools five scrambles of 64 thrust directions each, 100 equally spaced midpoint epochs and 256 viewing directions per epoch. Weight each retained snapshot equally. [Rates](sensitivity.csv) include ranges across the five scrambles. [Detailed counts](visibility.csv) also give seed 918 at 200 epochs and 1,024 views, plus checks at weaker and stronger thrust. At the target the fine grid changes the projected recovery for that seed by less than 0.004 percentage points in each fit. The spread from changing the thrust directions is larger. The graphic comes from [plot.py](plot.py).

Do not interpret these exposure fractions as the probability of finding an engine. A survey sees each system at a particular age and angle. Its selection, noise, velocity cuts, unresolved multiplicity and background contamination matter. This experiment omits tides, passing stars, stellar mass changes, any steering and the inner binary's varying gravitational field. The 200 au boundary is a modelling choice. Radial confinement alone cannot certify a safe orbit or retention of planets.

**Independent test reserved.** Use future astrometry and a previously unused wide system with full covariance. Before evaluating it, fix the thrust history, observation window and selection cuts. Model the inner binary explicitly, propagate physical velocity errors and compare with a control population of ordinary encounters. No further targets were inspected here.
