# Cross-system validation: PSR J1757−1854

**Moussa El Najmi (@moussan) · 22 December 2026 · GPT-6-assisted independent analysis.**

This follow-up is part of the existing [Double Pulsar orbital-braking pilot](../README.md), not another pilot or desk submission. It uses a physically different binary and a separate nine-year timing campaign, not disjoint epochs of the same binary. No reuse of C-00112's held-out pulsar or other reserved data. The new data test the model's transferability and observational sensitivity. They do not furnish an independent repeat of the strong J0737−3039A/B measurement.

## Result

At I = 10^38 kg m², the same prechosen aligned 0.5% spin-down-powered photon recoil would add **112.64 ppm** of decay in J1757−1854. The published formal uncertainty of the *observed* orbital derivative alone corresponds to **379.21 ppm**, and the intrinsic derivative is additionally limited by the uncertain distance and Galactic acceleration. Even with all corrections and masses held fixed perfectly, a nominal one-sided 5% false-flag test would detect the model just **8.89%** of the time (8.8908% in simulation), versus 82.14% analytically in the original target. The second system therefore supplies an independent sensitivity check, not a second exclusion or a detection. With zero corrected residual and only the formal error, the hypothetical 95% upper fraction would be 2.76%, already much weaker than 0.206% in J0737. **That hypothetical endpoint is not a measured J1757 bound.**

![Comparison of the fixed benchmark with formal timing uncertainty, and conditional detection power](recoil-comparison.svg)

To have 90% power for this specific benchmark at nominal 5% false-flag probability, a total effective Gaussian uncertainty of about 2.03e-16 s/s (38.49 ppm) would be needed at the nominal inertia, about 9.85 times smaller than the currently published formal timing error alone. At 1.39e38 kg m², the authors' illustrative inertia prior, the benchmark signal increases to 156.57 ppm; the measurement remains underpowered. An independent distance and a sufficiently accurate Galactic acceleration model remain essential.

## Source integrity and interpretation

- Input is [Singha et al. (2026), MNRAS 553, stag1861](https://doi.org/10.1093/mnras/stag1861), [version of record](https://academic.oup.com/mnras/article/553/1/stag1861/8845836), Table 2, Section 4.3/Eqs. 12 and 13, Section 4.4, Table 4 and Appendix B. The [local plan](plan.md) preceded inspection of the detailed tables, but it incorrectly attributed the latest paper to Cameron et al. in its bibliographic note (Cameron led the 2023 precursor). Correct attribution is Singha et al.; the plan is retained unchanged with its checksum. The plan is not an externally registered test.
- The paper frees XPBDOT in the DDGR mass fit; masses therefore are not fixed by requiring the observed decay equal the GR quadrupole term. Higher-order contributions to periastron advance shift the predicted leading GR derivative by 24–37 ppm in the mass-rescaling sensitivity checks. The independent component-mass/eccentricity rectangular perturbation is ±261 ppm; it is not a propagated confidence interval and ignores the much stronger constraint on total mass. A future precision test needs the joint timing covariance and higher-order relativistic radiation terms.
- We manually transcribed the few required factual values to [inputs.json](inputs.json); no original paper, figure, complete source table or raw TOAs are redistributed. Spin derivative is observed, and the nominal calculation treats it as approximately intrinsic. [Conditional correction scenarios](conditional-correction.csv) account for the same external Doppler drift in both spin and orbit; the zero-recoil reference would change intrinsic spin-down by +0.407%. No external correction or distance is inferred by assuming GR. The conditional reference correction is merely algebraic, not observational.
- An uncorrected apparent excess of about 1495 ppm is not an intrinsic anomaly. The source paper reports that dispersion-measure distances disagree, and its Galactic acceleration model has a distance-dependent systematic error. We did not digitize its Fig. 8 or assign an invented probability to its distance range. We cannot give a unique corrected residual, combine these corrections as independent Gaussian errors, or quote a physical upper limit. The hypothetical correction required under no brake differs from the one required under a 0.5% brake by only 5.96e-16 s/s. At fixed Galactic term this is equivalent to 0.56 kpc in the Shklovskii term alone (not a measured distance change). A true distance change also affects the Galactic term.
- The isotropic spin mass-loss contribution of +6.78e-17 s/s is included separately in the counterfactual correction, since Singha et al.'s Eq. 12 does not list it. It is about 12.85 ppm; small now but material at target precision. Recoil changes orbital work without double-counting mass loss. The benchmark peak power fraction is 1.009% because of eccentricity, even though the RMS-speed scale is 0.5%. The power budget demands a nominal f no larger than 49.55% for the fixed orbital steering law.
- Independent quadrature with 8,192 and 65,536 phases recovers zero mean push and unit normalized work for immediate velocity tracking. Delays of P/8 and P/4 yield work factors +0.37656 and −0.17298. Equal-work natural drag has exactly the same scalar timing signal. These are constructed degeneracies; no evidence for natural drag or artificial technology is claimed.

## Code and reproduction

[Comparison budget](comparison-budget.csv) · [Conditional external corrections](conditional-correction.csv) · [Distance diagnostics](distance-diagnostics.csv) · [Mass and inertia checks](model-sensitivity.csv) · [Orbit integration](orbit-integral.csv) · [Gaussian controls](conditional-trials.csv)

The code checks two independent power conversions, analytical recoil identity, Shklovskii conversion, orbit quadrature convergence, and Gaussian tail probabilities. Second clean numerical run reproduced all six CSVs byte-for-byte.

From this folder, using Python 3.12.16, NumPy 2.3.5 and optionally Matplotlib 3.10.8:

```sh
sha256sum -c MANIFEST.sha256
python validate.py /tmp/j1757-check
for f in comparison-budget.csv conditional-correction.csv distance-diagnostics.csv model-sensitivity.csv orbit-integral.csv conditional-trials.csv; do
    cmp "$f" "/tmp/j1757-check/$f"
done
python figure.py
```

[Joint draft manuscript](Manuscript.md) compares both systems, with equations, results, limitations and requirements for future independent J0737 epochs. The draft is AI-assisted, not submitted or peer-reviewed. No SETI Commons IDs or PRs originated here. The original pilot and all other holdouts are unchanged.
