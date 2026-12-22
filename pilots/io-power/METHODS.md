# Testing a collector against the energy needed by Jupiter’s southern Io footprint

## Hypothesis and scope

A hypothetical collector removes energy from the Alfvén waves traveling from Io toward Jupiter’s southern auroral region. The receiver needs 500 GW continuously. Test a constant 500 GW withdrawal and an alternative controller that takes 70% of the momentary supply and can store or discard surplus. A necessary condition for either controller is that the remaining power can still support the southern main Alfvén wing spot at each sampled longitude.

The [local design](plan.md), [time](plan.time) and [digest](plan.sha256) follow visual inspection of the figures and precede the budget calculation. This exploratory study has no external registration. The 2013 supply comparison, equal-mean rescaling, detailed proportional storage calculation and calibration simulations are follow-up diagnostics on the same pilot. They are not independent confirmations.

Prior work includes [electrodynamic power generation at Jupiter](https://ntrs.nasa.gov/citations/19980203952) and [tether studies around Io](https://www.esa.int/gsp/ACT/doc/ARI/ARI%20Study%20Report/ACT-RPT-MAD-ARI-07-4201-Tethers.pdf#page=217). The proposal here is a test of how the withdrawal rule affects the remaining auroral energy and the storage needed by a constant load. It assumes no particular tether could supply hundreds of gigawatts. A search of the recent Commons catalogue and relevant literature found no direct match for this comparison. This is not a priority claim.

## Sources and permissions

1. B. Bonfond, S. Hess, J.-C. Gérard, D. Grodent, A. Radioti, V. Chantry, J. Saur, S. Jacobsen and J. T. Clarke (2013). [Evolution of the Io footprint brightness I: Far-UV observations](https://doi.org/10.1016/j.pss.2013.05.023), *Planetary and Space Science* 88, 64–75. [ORBi record](https://orbi.uliege.be/handle/2268/147405). Figure 7, p. 70, southern main spot only. The authors modeled the H₂ output over 70–180 nm from Hubble STIS and ACS images in a 1997–2009 database. These are plotted estimates, with photon and image-model uncertainties. They are not raw counts.
2. S. L. G. Hess, P. Delamere, V. Dols, B. Bonfond and D. Swift (2010). [Power transmission and particle acceleration along the Io flux tube](https://doi.org/10.1029/2009JA014928), *Journal of Geophysical Research* 115, A06205. [ORBi record](https://orbi.uliege.be/handle/2268/71418). Equations 2–4 and Figure 5c, PDF p. 6. Use the voltage times the current for one hemisphere as the baseline supply.
3. S. L. G. Hess, B. Bonfond, V. Chantry, J.-C. Gérard, D. Grodent, S. Jacobsen and A. Radioti (2013). [Evolution of the Io footprint brightness II: Modeling](https://doi.org/10.1016/j.pss.2013.08.005), *Planetary and Space Science* 88, 76–85. [ORBi record](https://orbi.uliege.be/handle/2268/154993). Equations 2–3 and Figure 3c, p. 79, solid VIP4 supply per hemisphere. This companion study uses different current normalization and plasma assumptions. In particular the coefficient in its power formula is eight versus four in the earlier formula when expressed in terms of speed, magnetic field, density and radius. Both curves are scenarios. Neither directly measures power during the Hubble exposures.
4. The 12.96-hour Io–Jupiter synodic period is the [beat period in this radio study](https://arxiv.org/pdf/2503.18733#page=7). Only the period is used. It sets the energy scale for the storage calculation.

The [ORBi usage license](https://orbi.uliege.be/page/user-license) permits noncommercial research and software processing subject to its terms. The papers and figures remain with their respective rights holders. This folder distributes original code, derived numerical tests and an original chart. It excludes the papers, source figures and reconstructed point arrays. The [extraction script](extract.py) downloads the three papers locally and checks their SHA-256 hashes. The measured inputs and the physics of the plasma interaction are credited to the cited authors.

## Extracting the measurements

* In the Bonfond PDF on page 7, the black marker path in the lower right panel is painted twice. Require identical paths and use one. Read the central horizontal stroke of each ten-segment star. There are 1,050 distinct positions with 1,043 distinct longitudes. Match the gray error bars separately in drawing order. Each midpoint agrees within 0.08 PDF points per coordinate. Use the half height of the error bar for a sensitivity shift. The horizontal tick range is **0–400°** even though observations end before 360°. The vertical range is 0–50 GW.
* In the 2010 model, read the embedded grayscale panel between horizontal rules corresponding to 500 and 1,000 GW. Estimate the line center by weighting pixels by darkness after masking text, axes and ticks. For the 2013 curve use the upper solid line in the panel spanning 800–1,400 GW. Threshold the ink and retain up to five pixels from the first inked row in each column to avoid the lower dotted curve.
* Interpolate periodically in System III longitude. [Checks](checks.csv) give the largest gaps between samples, including the excluded axis ticks around 0°, and discrepancies from approximate visual readings at seven longitudes per curve. Those visual checks are coarse and use the same figures. The earlier peak is close to the plot boundary. Pixel extraction is less precise there. [Audit](audit.csv) repeats the earlier test with changed thresholds, omitted sectors, removal of the interpolated seam and ±10 GW offsets. The count changes from 36 to 18–76 under those offsets. Dropping any one 30° sector still leaves a shortfall in the earlier model.

## Budget and falsification rule

Let S be the modeled generated power on the southern branch, U the measured UV output, β the portion of that output attributed to this branch and η the maximum effective fraction of residual power that emerges as UV light from this spot. All powers are in GW. If D is diverted and no other power is available, the spot requires βU ≤ η(S − D). Thus the sampled ceilings are

$$
D_{\max}=\min_i(S_i-\beta U_i/\eta), \qquad
f_{\max}=\min_i(1-\beta U_i/(\eta S_i)).
$$

A design fails this screen if any modeled margin is negative. The observations have temporal correlations and uneven coverage. The number of negative margins is descriptive. No binomial test is applied to the real spot estimates. The extrema constrain only the points sampled under these assumptions. Compatibility leaves unobserved times unconstrained.

The main calculation uses β = 1 and η = 0.20. Bonfond et al. give approximately 0.18 of emitted UV power per unit of incident electron power. Rounding up to 0.20 and assuming perfect delivery from remaining waves to precipitating electrons is intentionally favorable to extraction. We reserve nothing for other spots, the tail, reflection, mirroring or losses. This choice supplies an optimistic conditional ceiling. The spot may include merged features, contributions from a broader interaction area or energy from earlier phases. Hess et al. (2013, p. 82) compare energy fluxes in view of this area mismatch. Our integrated-power comparison explicitly requires that the designated branch funds the attributed part of the whole spot. It fails as a physical description if power comes from a larger reservoir, feedback changes generation, or the observed light has significant memory.

[Instantaneous results](instant.csv) vary the propagation offset, UV yield, error bars and supply. Longitude shifts add to the measured longitude when evaluating S. [Coupling tests](coupling.csv) lower β and η separately and include a zero-load consistency check. Allowing only half the measured light to draw from this branch removes the baseline 500 GW conflict. The 20% scenario requires a supply multiplier of max[(500 + U/0.20)/S] = 1.0437 under the earlier curve. With everything else fixed, scaling S as the square root of plasma mass density would require 1.089 times the assumed density. This is a sensitivity calculation, not a density measurement.

[Model comparison](compare.py) also normalizes the 2013 supply to the earlier 360° mean. The constant-load cap rises from 475 to 532 GW even at equal mean power. An alternative variable controller that takes 500 divided by the mean supply draws the same average as the fixed controller. It fits all sampled budgets under both curves. In the earlier model it draws 68.4% and needs approximately 272 GWh of lossless storage. With any charging loss, that exact equal-mean setting has insufficient energy over a cycle.

## Steady delivery

The [sector analysis](budget.py) uses averages of the supply and median UV estimates in twelve equal-duration bins of 30°. Each bin contains 15–273 plotted points. [Sectors](sectors.csv) and [shortfalls](shortfalls.csv) show the difference between a typical margin and the worst sampled margin. Averages can conceal deficits. Taking the brightest observed spot in each bin instead creates a hypothetical repeating duty cycle, not a time series observed by Hubble. [Stress tests](stress.csv) and [loads](loads.csv) give the minimum storage when a collector may use all spare power in those composite scenarios.

The separate [proportional dispatch](store.py) always draws fS, conditional on passing the spot checks. The receiving load stays at 500 GW. Assume a periodic supply, uniform longitude progression, unlimited charge and discharge rates, no leakage and no external source. Charge only on surplus, with efficiency q of 1 or 0.9. Count storage in deliverable GWh. For each time step compute the net demand on the store

$$
d_j=\Delta t\left[\max(500-fS_j,0)-q\max(fS_j-500,0)\right].
$$

Positive cycle sum is infeasible. Otherwise the minimum capacity with curtailment is the maximum positive cumulative deficit over any contiguous interval, including intervals wrapping through the cycle boundary. That interval must be covered, and filling the store whenever possible meets every such interval at this capacity. Compute it using prefix sums over two cycles. A separate bisection simulates four cycles starting full and agrees to within 0.00001 GWh. [Dispatch](dispatch.csv) repeats at 3,600 and 7,200 steps. At 70% withdrawal the earlier model needs 236.19 GWh for either charge efficiency. Even at 90% the surplus suffices between the limiting low-power intervals. This calculation does not bound storage in an unmeasured real cycle.

## Error experiment

[simulate.py](simulate.py) uses 100,000 common random draws per case with seed 220126. Set true input to the selected model at the sampled longitudes. Generate synthetic UV output as an effective yield of 5%, 10% or 15% times the energy remaining after a true constant withdrawal of 0 or 500 GW. The analyst always tests 500 GW with a 20% ceiling but uses a single supply multiplier exp(σZ) for the whole curve, where Z is standard normal. A second experiment also multiplies UV by an independent exp(0.05Z′). These are hypothetical calibration stresses, without fitted error distributions.

For synthetic UV of this form the required supply multiplier is affine in 1/S. Its maximum is at one of the two extreme supplies, checked against all points. For supply uncertainty alone, the rejection probability is the standard-normal CDF of the natural log of that maximum divided by σ. [Trials](trials.csv) compare the simulation and analytic tail. At 10% yield and σ = 0.10 the test rejects 500 GW when there is actually no diversion in 99.96% and 63.40% of cases for the 2010 and 2013 supplies respectively. When the 500 GW collector really exists, the corresponding erroneous rejections are 29.49% and 0.41%. The largest Monte Carlo standard error per rate is 0.16 percentage points. The paired trials cannot establish the real rate of false technosignature claims. Passing the test is not a positive identification.

[Reproduce](README.md#reproduce) · [Chart code](chart.py) · [File digests](MANIFEST.sha256)
