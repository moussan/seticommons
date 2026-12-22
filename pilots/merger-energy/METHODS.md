# From two mass and spin regions to an energy budget

## Measurements and scope

The source is [M. Isi, W. M. Farr, M. Giesler, M. A. Scheel and S. A. Teukolsky, *Testing the black-hole area law with GW150914*](https://arxiv.org/abs/2012.04486v2), [Fig. 4 and Table I, page 3](https://arxiv.org/pdf/2012.04486v2#page=3), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We digitized the joint regions, calculated new extrema and error proxies, and made our own graphic. No paper, source artwork, posterior samples or vector traces are bundled. The original authors are not responsible for this interpretation.

[contours.py](contours.py) requires this article version with SHA-256 `291d187b937e3495d13932ccf9ba8ff23b1d1fb370c383bfadbe0fa64aa85951`. It reads the centerlines of the closed vector paths, checks path colors, closure, segment counts and the six ticks per axis, then maps the plotting box linearly onto mass 50–100 and spin 0–1. Each interior encloses 90% of the probability according to the source. No probability density within the region is assumed for the extrema.

| Role | Input to Fig. 4 | Redshifted mass in solar units | Dimensionless spin | Segments |
| --- | --- | ---: | ---: | ---: |
| Reference prediction | Prepeak inspiral, GR remnant fit | 69.58 | 0.68 | 83 |
| Primary observation | Fundamental mode, start at +3 ms | 71.64 | 0.74 | 117 |
| Alternative observation | Fundamental and first overtone, start at peak | 67.64 | 0.63 | 98 |

These numbers are marginal medians used as anchors. Combining them into a pair does not yield a joint mode. We exclude the full-signal fit because it uses both data segments. We never multiply the two ringdown likelihoods. Testing whether two regions contain a compatible pair does not produce a 90% interval for an energy fraction.

## Hypothesis and counterfactual

Use a neutral Kerr model with spin magnitude $a$ in $[0,1]$ and units $G=c=1$. The [Christodoulou–Ruffini mass formula](https://doi.org/10.1103/PhysRevD.4.3552) gives the irreducible mass $H$ and spin-energy reservoir $T$ as

$$
h(a)=\sqrt{\frac{1+\sqrt{1-a^2}}{2}},\qquad H=Mh(a),\qquad T=M-H=M g(a).
$$

The first state is the remnant predicted from the early data with no collector. Assume a device depletes fraction $x$ of $T$ before the chosen ringdown fit and exports fraction $\eta$ of the depleted energy. Both fractions are in $[0,1]$. With no additional mass supply or charge,

$$
T'=(1-x)T,\quad M'=M-\eta xT,\quad H'=H+(1-\eta)xT,\quad a'=2(H'/M')\sqrt{1-(H'/M')^2}.
$$

The exported fraction of the original total is $1-M'/M$. A common redshift cancels. The limit $\eta=1$ preserves horizon area and $\eta=0$ models dissipation with no useful export. Requiring $H'\ge H$ is an assumption about this idealized transition between Kerr states. The area theorem alone does not compare a real remnant with a counterfactual one. We do not model the required torque, direction, rate or backreaction.

## Numerical checks

1. **Fixed efficiencies.** [energy.py](energy.py) uses the conserved quantity $U=M-\eta T$. At fixed $U$, the ratio $T/U=g/(1-\eta g)$ increases with spin. For any common $U$, the largest depletion uses the highest feasible initial spin and the lowest feasible final spin. Both occur on boundaries, even for nonconvex interiors. Each segment pair gives enclosing ranges of $U$ and $T/U$ from its coordinate extrema. Disjoint ranges of $U$ discard a pair. Otherwise $1-\min(T'/U)/\max(T/U)$ bounds the objective. Root solving at overlapping endpoint values produces feasible pairs. Bisection of remaining high-bound segments narrows the numerical gap to $2\times10^{-6}$ in depletion.
2. **All efficiencies.** [envelope.py](envelope.py) instead varies both endpoints subject to $r=M'/M\le 1$ and $r\ge h(a)/h(a')$. At fixed masses, increasing the initial spin and lowering the final spin relaxes the area condition and maximizes $x=1-rg(a')/g(a)$. It leaves export unchanged. Thus the two boundaries also suffice here. Use the larger of the mass-ratio and area lower bounds for $r$ on each segment pair. Evaluate feasible endpoints and refine until the remaining numerical gap for each objective is at most $10^{-5}$. Recover $\eta=(1-r)/(xg(a))$ for positive depletion. Both solvers use ordinary floating point. The `upper` columns give numerical tolerances added to attainable values. No interval-arithmetic certification or comparable measurement precision is implied.
3. **Independent checks.** [check.py](check.py) uses $h=\cos(\arcsin(a)/2)$ and $a'=\sin(2\arccos(H'/M'))$ to verify all 62 recorded solutions, including endpoint positions. A separate ray-crossing test tries masses from 50 to 90 by 0.2 and spins from 0.4 to 0.9 by 0.002. Among matching examples it selects a pair near the medians with coordinate scales 10 and 0.1. Empty example fields occur only when the optimizer also bounds the target away. Counts represent grid cells and carry no posterior weight. Replacing contours by bounding rectangles allows the extreme spin pair at $r=h(a)/h(a')$. The code checks that both masses can attain this ratio.
4. **Boundary tests.** Scale each region around its own medians by 0.90 or 1.10. Separately translate the starting spin by ±0.005 and the ending spin by the opposite amount. These are arbitrary perturbations, with no reassignment of credible levels. The opposing shifts move the late, reversible maximum between 68.0% and 71.8%.

## Synthetic false alarms and sensitivity

[trials.py](trials.py) integrates the covariance of each uniformly filled polygon by signed triangle moments. We multiply by $4/(-2\ln 0.1)$ to approximate an estimator covariance. This conversion would be exact for the 90% ellipse of a bivariate Gaussian because a filled unit disk has variance 1/4 on either axis. We check the conversion on a synthetic ellipse. The observed contours curve and the resulting [scales](moments.csv) are proxies only. Assume independent estimation errors between segments and retain the mass and spin correlation within each segment. The sum of their covariances is $C$. All simulated signals start from $(69.58,0.68)$.

- **Directional test.** Let $t$ be the model shift for $x=0.5,\eta=1$. For a simulated difference $d$ between estimates, the score is $t^\top C^{-1}d/\sqrt{t^\top C^{-1}t}$. Flag values above 2.32635 for a one-sided 1% Gaussian test using one specified direction. We also rescale both quoted standard errors and test true standard errors 25% larger than quoted. Each row uses 100,000 draws, seed 150914, with common noise across scenarios within a ringdown fit. We check rates against the analytic normal tail. The score tests synthetic observations only.
- **Disjoint-region test.** [overlap.py](overlap.py) subtracts each fit's median pair from its shape, then translates the second shape by the simulated model shift plus relative noise with covariance $C$ or $1.25^2 C$. The test flags any failure of the two regions to overlap, regardless of direction. It checks a convex outer bound, containment and edge intersections. Checks include two crossing rectangles and reversing the region order. Each row uses 20,000 trials, seed 310914. Monte Carlo standard error is about 0.15 percentage points for the 4.40% null rate and 0.35 points for the 49.25% half-drain rate.

These simulations treat errors as unbounded translations of rigid shapes, even near the physical spin limits. They ignore waveform systematics, posterior priors, cross-segment correlations and changes of precision with true spin. They illustrate how one screen can fail under explicit assumptions. They do not calibrate an astrophysical detection.

## Relation to prior work

[Hsiao et al.](https://arxiv.org/abs/2106.15181) discuss power sources and observable signatures of collectors around black holes. [Ghosh et al.](https://arxiv.org/abs/1704.06784) test whether different portions of gravitational-wave signals imply consistent remnants. Isi and colleagues already compare these regions. [Isi and Farr](https://arxiv.org/abs/2202.02941) examine the dependence of ringdown inference on timing and modeling. This pilot asks a narrower question about the largest spin-reservoir drain and separately the largest export consistent with these shapes. No claim of priority is made.

The [plan](plan.md), [digest](plan.sha256) and [local UTC time](plan.time) record a retrospective design after reading the paper. They are not an external registration. The continuous-efficiency envelope, separate export objective, 5% guide and direct disjoint-region simulations extend the original design.
