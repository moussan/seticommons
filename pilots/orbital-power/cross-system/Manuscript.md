---
title: "Constraints on velocity-directed photon recoil in relativistic double neutron-star binaries"
author: "Moussa El Najmi · @moussan"
date: "22 December 2026"
---

**Independent research manuscript · GPT-6-assisted analysis and writing · Not submitted or peer-reviewed**

## Abstract

An apparatus that redirects pulsar spin-down luminosity preferentially along the instantaneous orbital velocity would exert a recoil opposing the pulsar's motion. Over an ideal closed orbit, a velocity-proportional momentum flux has zero vector impulse but extracts nonzero orbital energy, producing excess orbital decay. We derive a dimensionless timing sensitivity for this deliberately narrow model and compare two independently observed double neutron-star binaries using published timing-summary measurements. For PSR J0737−3039A/B, the observed fractional decay residual is −37 ± 63 ppm; an aligned beam scaled to 0.5% of pulsar A's spin-down luminosity predicts +161.63 ppm, a 3.15-standard-deviation discrepancy under the published Gaussian summary and fixed calibration. The conditional one-sided 95% upper bound is 0.2061%. In PSR J1757−1854, analyzed here for the first time in this project using a separate nine-year timing campaign, the same beam fraction predicts +112.64 ppm at a nominal moment of inertia of $10^{38}$ kg m². The formal error of the observed period derivative is 379.21 ppm, before the poorly constrained kinematic corrections. Even with those corrections fixed, conditional detection power is only 8.89% at a nominal 5% false-flag probability. An effective uncertainty of approximately 38.5 ppm would be required for 90% power at this benchmark. The second binary illustrates the sensitivity and distance limitations of the proposed observable; it does not provide a second measured exclusion. No evidence of technology is found, and an equivalent natural drag is observationally degenerate with this scalar timing signal.

## 1. Introduction

Relativistic binary pulsars permit precise comparisons between observed orbital-period evolution and gravitational-radiation predictions. This work uses those comparisons to ask a narrowly defined technosignature question rather than to infer intelligent origin from timing anomalies. Directed recoil powered by an emitter's existing spin energy could increase the decay of an orbit without imparting a sustained mean thrust to the binary. Prior work has considered propulsion of pulsar binaries by asymmetric mass ejection (Vidal 2024), spin-down mass loss as a physical correction (Hu et al. 2020; Kramer et al. 2021), and natural drag as a timing observable (Pani 2015, for periods exceeding a day; not a quantitative model of these tight binaries). The present calculation isolates a photon-momentum law and its steering dependence; no global priority is asserted.

The original J0737 analysis is available with code and checks in our [public research archive](https://github.com/moussan/seticommons/tree/independent-pilots/pilots/orbital-power). The distinct J1757 validation uses the published nine-year timing solution of Singha et al. (2026), not the cumulative earlier six-year solution as an extra independent measurement. A different binary is an independent physical sample for the transfer calculation; it is **not** an independent observing-epoch replication of J0737.

## 2. Recoil model

Let $m_A,m_B$ be the masses of the emitting pulsar and its companion, $M=m_A+m_B$, $\mu=m_Am_B/M$, $P_b$ the orbital period, and $L$ the existing spin-down power. In the Newtonian two-body orbit, the relative root-mean-square speed and binding-energy magnitude are

$$V=(2\pi GM/P_b)^{1/3},\quad V_A=(m_B/M)V,\quad E=\tfrac12\mu V^2.$$

Consider a recoil force proportional to the pulsar velocity, $\mathbf F=-fL\mathbf v_A/(cV_A)$, with $f$ the fraction defined at the RMS speed. For fixed orbital-plane steering offset $\delta$, the time-averaged work removed from the orbit is

$$W=-\langle\mathbf F\cdot\mathbf v_A\rangle
  =\frac{fLV_A}{c}\cos\delta.$$

For immediate aligned steering, $\int \mathbf v_A\,dt=0$ over a closed orbit, but the scalar work remains positive. By Kepler's relation $E\propto P_b^{-2/3}$, the added period derivative is

$$\Delta\dot P_b=-\frac{3P_b}{2E}W,\qquad
K=\frac{3P_b LV_A}{2Ec\left|\dot P_{b,\mathrm{GR}}\right|}.$$

$$y=\frac{\dot P_{b,\mathrm{int}}-J}{\dot P_{b,\mathrm{GR}}}-1
   =K f\cos\delta.$$

Here $y$ is positive for faster decay and $J=2P_bL/(Mc^2)$ is the ordinary positive period derivative from slow isotropic spin-energy mass loss. In using J0737's published ratio this correction is already included, so it is not subtracted again. The remaining luminosity is assumed to have no net recoil in the emitter frame. The law requires an apparatus mechanically coupled to the pulsar, escaping photons, and unchanged total rest-frame spin loss; its engineering feasibility is not established. Terms beyond first order in $v/c$ for the recoil conversion are neglected. At eccentricity $e$, the peak beam fraction is $f\sqrt{(1+e)/(1-e)}$; physical power accounting requires this not exceed unity.

For a delayed steering command, replace the instantaneous velocity in the momentum flux by the velocity at time $t-\tau$. The normalized work is the velocity autocorrelation $\langle\mathbf v_A(t)\cdot\mathbf v_A(t-\tau)\rangle/V_A^2$. It can be positive, zero, or negative; a limit on aligned recoil is therefore not a limit on all reradiated energy.

## 3. Data and analysis

**J0737−3039A/B.** We use Kramer et al. (2021), Table IV and Eqs. 43–48. Their published intrinsic decay ratio is consistent with general relativity and includes external and spin mass-loss corrections. The original pilot obtained $K=0.03232514$ using the authors' spin-loss calibration and compared its predicted residual to their joint ratio. We retain the signed measured residual and the reported uncertainty; for fixed calibration, the one-sided Gaussian upper endpoint is $U_f=(y+1.644854\sigma_y)/K$.

**J1757−1854.** We fixed the target and 0.005 benchmark before opening the detailed numerical table, after reading bibliographic summaries that included rounded system properties and the older distance-limited precision warning. We use Singha et al. (2026), Table 2 and Sec. 4.3–4.5. Their DDGR fit allows a free excess-period-derivative parameter, XPBDOT, so the component masses are not constrained by requiring the observed orbital decay to equal the GR prediction. The central rounded mass ratio is normalized to their separately printed total mass. From their period, eccentricity and masses we compute the leading eccentric quadrupole prediction

$$\left|\dot P_{b,\mathrm{GR}}\right|=\frac{192\pi}{5}
 \left(\frac{2\pi T_\odot}{P_b}\right)^{5/3}
 \frac{m_A m_B}{M^{1/3}}\frac{1+\frac{73}{24}e^2+\frac{37}{96}e^4}{(1-e^2)^{7/2}},$$

where the mass arguments in this equation are in solar units and $T_\odot=GM_\odot/c^3$. We use $L=4\pi^2 I\dot P_s/P_s^3$, with nominal $I=10^{38}$ kg m², varying $I$ separately. The observed spin derivative is only an approximate intrinsic value; conditional corrections use a common fractional Doppler drift for both spin and orbit. No distance is obtained by forcing the GR residual to vanish.

## 4. Results

| Quantity | J0737−3039 A/B | J1757−1854 |
|:--|--:|--:|
| RMS emitting star speed (km/s) | 301.73 | 267.27 |
| Spin-down power (W) | $7.59\times10^{26}$ | $1.04\times10^{27}$ |
| Binding energy (J) | $2.51\times10^{41}$ | $1.86\times10^{41}$ |
| $K$, fractional decay per unit $f$ | 0.032325 | 0.022528 |
| Shift for $f=0.005$ (ppm) | 161.63 | 112.64 |
| Timing standard uncertainty (ppm) | 63, corrected ratio | 379.21, **formal observed only** |
| Measured positive-decay residual (ppm) | −37 ± 63 | Not identified independently |
| 95% upper endpoint at aligned steering | 0.2061% | No observational bound |
| Conditional power at $f=0.005$ | 82.14% | 8.89% (formal error only) |

: Two systems, same fixed 0.5% steering law. Powers use different stated inertia calibrations: the J0737 value is from the published spin-loss term; J1757 assumes nominal $I=10^{38}$ kg m². The precision columns are intentionally not equivalent: the second excludes all kinematic and mass-model uncertainty.

![Conditional signal and detection-power comparison.](recoil-comparison.svg){width=100%}

**Figure 1.** Predicted decay shift compared with the timing standard error, and conditional Gaussian detection power. The J1757 curve assumes a perfectly known kinematic correction and fixed GR prediction. It is a sensitivity scenario, not a fit to the corrected intrinsic orbital derivative. The threshold is the 95th percentile of the no-brake Gaussian. Points show the fixed benchmark.

For J0737, the observed value is 3.15 standard deviations below the aligned 0.5% model. An offset of at least 65.66° or a steering delay of approximately 1,598 s can evade the nominal bound; a doubled timing uncertainty also permits the model. The result is a conditional exclusion, not a general limitation on technological energy use.

In J1757, the nominal benchmark corresponds to $5.22\times10^{24}$ W of directed power at RMS speed and $4.65\times10^{21}$ W of extracted orbital work. Owing to its eccentricity (0.605817), peak beam power is 1.009% of $L$. The predicted derivative shift is $-5.94\times10^{-16}$ s/s. An independent integration of the Kepler ellipse at 8,192 and 65,536 uniformly spaced mean anomalies gives unit work ratio and mean normalized thrust below $1.3\times10^{-15}$. Delays of $P_b/8$ and $P_b/4$ reduce or reverse the work, yielding +42.42 and −19.48 ppm relative to zero brake.

## 5. Kinematic degeneracy, error controls and limits

The external correction $C=\dot P_{b,\mathrm{Gal}}+\dot P_{b,\mathrm{Shk}}$ combines differential Galactic acceleration and the Shklovskii term. The latter is $P_b\mu_T^2d/c$ in SI units. Singha et al. show that plausible electron-density model distances remain mutually inconsistent and the inferred excess depends on the Galactic potential. Their Eq. 12 does not list the additional ordinary spin mass-loss contribution; for this comparison we retain it separately ($6.78\times10^{-17}$ s/s at the nominal observed spin derivative). The predicted observation is

$$\dot P_{b,\mathrm{obs}}=-\left|\dot P_{b,\mathrm{GR}}\right|+C+J-fK\left|\dot P_{b,\mathrm{GR}}\right|.$$

The observed J1757 derivative is $-5.282(2)\times10^{-12}$ s/s and the leading GR prediction is $-5.27418\times10^{-12}$ s/s using the central parameters. Omitting external corrections would yield an apparent +1495 ppm excess, an invalid interpretation of the intrinsic residual. As algebraic counterfactuals, not distance measurements, zero recoil requires $C=-7.884\times10^{-15}$ and the 0.5% brake $C=-7.287\times10^{-15}$ s/s. Their difference, $5.96\times10^{-16}$ s/s, is much smaller than the formal timing error and equivalent to only 0.56 kpc in the Shklovskii term at *fixed* Galactic acceleration. This is a scale comparison; a distance change also changes the Galactic term.

At zero corrected residual and fixing all other parameters, the formal-error-only hypothetical upper endpoint is 2.76% of spin-down power for J1757, not a measured bound. Varying the mass calibration to the authors' two corrected total-mass estimates at central mass ratio changes leading GR decay by −24 and −37 ppm. Varying rounded component-mass and eccentricity errors over a rectangle yields about ±261 ppm sensitivity; this is not a joint probability model and can violate the tighter total-mass constraint. The authors' illustrative inertia prior, $I=1.39\times10^{38}$ kg m², increases the signal to 156.57 ppm; varying $I$ over the separate illustrative range $0.8$–$2.0\times10^{38}$ kg m² gives 90.11–225.28 ppm. Higher-order gravitational radiation and timing covariances must be accounted for at tens of ppm.

For a Gaussian residual, the conditional probability of flagging excess decay is $1-\Phi(z_{0.95}-fK/\sigma_y)$. Holding the correction fixed for J1757, 250,000 seeded Gaussian trials per scenario give 4.9796% false flags under no recoil, 8.8908% detections under the benchmark and 4.9676% erroneous exclusions of that benchmark. The analytic rates are 5%, 8.886% and 5%. Equal-work natural drag gives exactly the same flag rate; the statistic alone cannot identify its cause. These are synthetic errors on released summaries, not time-of-arrival simulations or calibrated coverage under actual distance uncertainties.

## 6. Conclusions and next experiment

The J0737 result conditionally disfavors the aligned benchmark. The independent J1757 data characterize a weaker test, not confirmation of the exclusion. Under a Gaussian sensitivity scenario, J1757 would require an effective uncertainty of about $2.03\times10^{-16}$ s/s (38.5 ppm), a 9.85-fold improvement over the formal error alone, to reach 90% detection probability at the fixed benchmark. The source's poorly constrained external correction makes that precision target more demanding. The scientifically strongest next experiment is a preregistered re-fit of **nonoverlapping** timing epochs of J0737 using independently measured distance, proper motion, Galactic acceleration, joint parameter covariance, standard spin-mass loss and higher-order GR. Do not treat a cumulative timing release as independent. An anomaly would need independent detection, energetic and directional consistency, and environmental controls. We make no discovery or population claim.

## Data availability and reproducibility

The two analyses rely only on public numerical timing summaries. The original J0737 input and reproduction scripts are in the parent research directory; the new J1757 calculation uses the manually transcribed [source parameters](inputs.json), [local plan](plan.md), [code](validate.py), deterministic CSV outputs and [read-me](README.md). The two independent numerical implementations of orbital work use the analytic rms-speed identity and a uniform mean-anomaly quadrature. Spin luminosity is cross-checked via both spin period and frequency; Shklovskii conversion is checked against the published approximate coefficient. The latter check uses the same public proper-motion parameters and is arithmetic, not independent measurement.

The new calculation was repeated twice with Python 3.12.16 and NumPy 2.3.5; every generated CSV reproduced byte-for-byte. The chart uses Matplotlib 3.10.8. No source paper, original table, TOAs, source figure or raw survey archives were redistributed. All previous held-out samples remain unopened. This study has neither formal SETI Commons registration nor an independent external review; the plan and file hashes are local documentation only. The plan's bibliographic reference to the latest J1757 study was misattributed to Cameron et al.; the correct first author is Singha, as shown here. The plan is preserved unchanged.

**Code and data:** [Public research archive / orbital-power / cross-system](https://github.com/moussan/seticommons/tree/independent-pilots/pilots/orbital-power/cross-system).

**Contribution and disclosure:** Moussa El Najmi (@moussan) directed the research priorities and authorized public research. GPT-6 assisted in hypothesis development, literature retrieval, computation, verification and manuscript drafting. This document is a working draft, not a published journal paper, reviewed SETI Commons contribution, or proof of extraterrestrial technology.

## References

1. Kramer, M. et al. (2021). Strong-field gravity tests with the double pulsar. *Physical Review X*, 11, 041050. [DOI: 10.1103/PhysRevX.11.041050](https://doi.org/10.1103/PhysRevX.11.041050). [arXiv:2112.06795v2](https://arxiv.org/abs/2112.06795v2).
2. Singha, J. et al. (2026). Detection of relativistic orbital deformation from improved timing of PSR J1757−1854. *MNRAS*, 553, stag1861. [DOI: 10.1093/mnras/stag1861](https://doi.org/10.1093/mnras/stag1861). Table 2, Sections 4.3–4.5, Figure 8, Appendix B.
3. Cameron, A. D. et al. (2023). New constraints on the kinematic, relativistic, and evolutionary properties of the PSR J1757−1854 double neutron star system. *MNRAS*, 523, 5064. [arXiv:2305.14733](https://arxiv.org/abs/2305.14733). Context only; not an additional independent dataset.
4. Peters, P. C. (1964). Gravitational radiation and the motion of two point masses. *Physical Review*, 136, B1224. [DOI: 10.1103/PhysRev.136.B1224](https://doi.org/10.1103/PhysRev.136.B1224).
5. Vidal, C. (2024). The Spider Stellar Engine: a Fully Steerable Extraterrestrial Design? [arXiv:2411.05038](https://arxiv.org/abs/2411.05038).
6. Hu, H. et al. (2020). Constraining the dense matter equation-of-state with radio pulsars. [arXiv:2007.07725](https://arxiv.org/abs/2007.07725).
7. Pani, P. (2015). Binary pulsars as dark-matter probes. [arXiv:1512.01236](https://arxiv.org/abs/1512.01236).
