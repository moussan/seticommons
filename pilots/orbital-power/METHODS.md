# From pulsar timing to a limit on directed power

## Where the measurements come from

The only observational input is M. Kramer et al. (2021), [Strong-Field Gravity Tests with the Double Pulsar](https://doi.org/10.1103/PhysRevX.11.041050), PSR J0737−3039A/B, [arXiv v2](https://arxiv.org/pdf/2112.06795v2). The authors performed the timing analysis. This pilot reinterprets their published summary measurements. It does not fit pulse arrival times or claim an updated ephemeris.

[model.py](model.py) checks SHA-256 `9d1b5b4dc304b1d6b1b11059a26d96ca97d1c0d43857523058f973c12bddc6a4` before using Poppler. It extracts orbital, mass and spin parameters from Table IV on page 20 and decay terms and ratios on page 23. The [arXiv record](https://arxiv.org/abs/2112.06795) lists the nonexclusive distribution license. The script retrieves the paper from the source. No paper, copied table, timing archive or source figure is redistributed here.

The [plan](plan.md), [time](plan.time) and [checksum](plan.sha256) record an exploratory design after reading the summary values. They have no external registration. Later timing data and other double neutron star systems stay outside this test. For validation, use a nonoverlapping observing span with independently determined external accelerations and a joint timing fit. Updating a cumulative data release alone would reuse this pilot's observations.

## How this differs from prior work

[Vidal (2024)](https://arxiv.org/abs/2411.05038) considers steering a spider binary by asymmetric mass ejection. [Hu et al. (2020)](https://arxiv.org/abs/2007.07725) and Kramer et al. analyze spin-down mass loss and relativistic dynamics. [Pani (2015 preprint)](https://arxiv.org/abs/1512.01236) illustrates how natural dynamical friction can change orbital periods. [C-00112](https://seticommons.org/contributions/112) studied a white-dwarf wind compensating gravitational radiation. This calculation instead conserves the existing spin energy loss rate and aims the photon momentum to *increase* orbital decay in a double neutron star. Its distinctive prediction is nonzero work with zero mean thrust and a calculable dependence on steering delay. The literature and Commons checks give context, without establishing priority.

## Recoil model

Let P be the orbital period, M the total mass, mA and mB the component masses, and μ their reduced mass. In the Kepler approximation the relative root-mean-square speed is V = (2πGM/P)^(1/3), the speed scale for A is Vₐ = V mB/M and the positive binding energy magnitude is E = μV²/2. The vis-viva relation and the time average of inverse radius give ⟨vₐ²⟩ = Vₐ² even for an eccentric orbit.

Assume an apparatus dynamically tied to A redirects a share of its steady spin-down luminosity L into escaping photons. In the instantaneous rest frame the net outgoing momentum rate is f L vₐ(t)/(c Vₐ), with vₐ the orbital velocity vector in the binary rest frame used to orient the beam. Other escaping power has zero mean momentum in the emitter frame. The model assumes negligible apparatus mass, no extra spin torque, no absorption by B, no compensating thrust and no new mass outflow. The 0.005 design peaks at a fraction 0.00546 near periastron. No mechanism for building or stabilizing such an apparatus is assumed.

The new force is minus the outgoing momentum rate. Its time integral vanishes on a closed ellipse because velocity integrates to displacement. Yet the scalar product with velocity is always negative. For a fixed in-plane rotation δ of the steering direction, define positive W as orbital power removed. To first order in recoil,

$$
W = fL(V_A/c)\cos\delta,\qquad
\Delta\dot P = -\frac{3P}{2E}W,\qquad
K = \frac{3P L V_A}{2 E c |\dot P_{\rm GR}|}.
$$

The period relation follows from E proportional to P raised to −2/3. W accounts for additional mechanical work. In the binary frame the photon energy changes through the motion of the emitter. The rest-frame spin-down energy budget stays fixed. We ignore higher orders in orbital speed over c for the extra force, while retaining the authors’ relativistic baseline. At this precision velocity-dependent corrections to the added force are small compared with the timing error.

Kramer et al. Eq. 43 gives A’s spin mass-loss contribution J to the period derivative. The slow isotropic mass-loss relation gives L = J M c²/(2P). The ordinary effect of this energy loss is already removed in Eq. 44. We add only the extra directed recoil. Using their Eq. 48 ratio R gives

$$
y=R-1,\quad {\rm E}[y]=K f\cos\delta,\quad
U=\frac{y+1.644854\,\sigma_R}{K}.
$$

Here positive y means faster decay, because the GR derivative is negative. Use the reported joint ratio, which includes correlated uncertainties and masses based on periastron advance and Shapiro shape. Keep the signed estimate, including negative results. U is a one-sided Gaussian upper bound on the aligned component with calibration fixed. It is neither a posterior probability nor a two-sided test for acceleration. The two-sided 95% upper endpoint is 0.268%. A reverse beam requires a separate lower-tail test.

## Cross-checks and limits

[orbit.py](orbit.py) independently evaluates the change in orbital energy and eccentricity vector by sampling the Kepler ellipse uniformly in mean anomaly. The relative acceleration perturbation g equals the extra force divided by mA, since B receives none. With relative r and v and specific angular momentum h, the perturbation to the eccentricity-vector derivative is

$$
\dot{\mathbf e} = [\mathbf g\times\mathbf h+
\mathbf v\times(\mathbf r\times\mathbf g)]/(GM).
$$

The code uses dimensionless position r/a and velocity v/V, then computes physical rates using g/V. The x component gives the scalar eccentricity change and the y component divided by eccentricity gives apsidal rotation. For velocity steering and constant rotation the quadrature agrees with the work formula to better than 10⁻¹¹ of the aligned signal. Across the tested cases extra apsidal and eccentricity rates are below 0.00002 of the corresponding Table IV errors. This checks one route for bias in the masses. A full timing refit would be needed to study all covariances.

For delay τ replace the steering velocity by vₐ(t−τ), including the speed-dependent amplitude. The normalized work is the velocity autocorrelation. With 512 and 8,192 phase points the work ratios agree within 10⁻¹¹. The first quarter-orbit crossing of the nominal upper limit occurs near 1,598 s. A constant inertial beam has zero mean orbital work over one closed orbit but can accelerate the barycenter. Its maximum apparent period derivative from line-of-sight recoil is P f L/(M c²), about 7.25 × 10⁻²⁰ at f = 0.005. The timing test neglects that small contribution. A precessing orbit is only approximately closed over one revolution.

[checks.csv](checks.csv) also tests the following conversions.

* Use G = 6.67430 × 10⁻¹¹ SI, c = 299792458 m/s, nominal solar GM = 1.3271244 × 10²⁰ SI and the TDB to TCB factor on page 21. Absolute powers use the published Doppler-scaled masses and neglect unknown systemic radial velocity. The dimensionless recoil scaling cancels common mass and period scaling.
* The speed inferred directly from projected semimajor axis and inclination falls 13.10 ppm below the Kepler estimate. Applying Eq. 19 reduces the difference to 0.42 ppm. The leading eccentric quadrupole prediction agrees with Eq. 45. The analysis uses the corrected prediction in Eq. 47.
* The observed derivative minus the combined external and mass-loss terms reconstructs R to 0.14 ppm after rounding. The measured spin frequency and derivative, evaluated with a fiducial moment of inertia of 10³⁸ kg m², reproduce Eq. 20 to its printed precision. This is a scaling check using observed spin parameters, not an independent luminosity estimate.
* [stress.csv](stress.csv) varies luminosity by twice the quoted mass-loss uncertainty, tries the paper’s wider inertia-prior ratio and varies the timing error. Each is a separate sensitivity test. Withholding corrections deliberately illustrates bias. A negative signed upper endpoint in a failure control signals tension even at zero braking. The ratio and the power calibration share inputs, so these tests do not give joint coverage over stellar structure.

## False flags and sensitivity

[simulate.py](simulate.py) reuses 250,000 standard normal draws with seed 73212026 for each of 11 cases. The paired draws explain the identical rates for identical physical predictions. The flag threshold is y > 1.644854 σ. Separately, reject the proposed aligned brake if y < 0.005 K − 1.644854 σ. The two questions are different. A true aligned brake triggers a flag in 82.25% of draws and is wrongly excluded in 4.94%. A 0.1% beam triggers a flag in 12.94%. Achieving 90% flag probability requires about 0.570% at this precision. Gaussian tail integrals check both simulated rates in [trials.csv](trials.csv). Sampling errors are at most 0.10 percentage points per rate.

Natural equal-work drag is a constructed degeneracy. We do not estimate its prevalence or assert such a medium exists here. Omission controls keep the quoted error fixed and remove just the indicated central correction. They do not describe a flaw in the published analysis. Timing alone cannot distinguish mechanisms with the same mean work. An attribution test would also need a directionally and energetically consistent escaping signal, separate control of environmental drag, and independent replication.

[Reproduce](README.md#reproduce) · [Figure code](figure.py) · [Checksums](MANIFEST.sha256)
