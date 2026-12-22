# White-dwarf alloy pilot: review-readiness addendum

**December 22, 2026 · Moussa El Najmi (@moussan) · AI-designed computation and writing assisted by GPT-6.** Independent, post-pilot checks. No desk lease, submission ID, registration, referee review or acceptance. The existing pilot, benchmark, selection, and predeclared prospective test are unchanged. All 477 reserved Gaia IDs remain unexamined in this follow-up; this is not independent astrophysical validation.

**Main advance:** the original 25/37 conditional exclusions have been independently recomputed from the exact archived selected input rows, then stress-tested for additional abundance offsets, template dependence, covariance and settling of the natural alternative. The shape of the limitation matters more than a simple exclusion count.

## Error envelope and composition

An arbitrary extra upward shift of delta dex in both companion-to-iron log ratios changes the deterministic upper bound to min(1, min_X(10^delta R_X^upper/r_X)). This is not a confidence interval. The detection-only column drops Cr-limit stars and ignores any Ni limit; the other column retains reported limits and allows the same ratio shift in them. No estimates of the distribution of systematic offsets are assumed.

| Extra differential correction (dex) | Exclusions, all 37 | Cr-detected, detections alone (31) |
|---:|---:|---:|
| 0 | 25 | 23 |
| 0.1 | 21 | 20 |
| 0.2 | 18 | 17 |
| 0.3 | 13 | 13 |
| 0.4 | 10 | 10 |
| 0.5 | 4 | 4 |
| 0.6 | 4 | 4 |

A nearly twofold upward ratio correction (0.3 dex) leaves 13 exclusions even using detections alone. This is a sensitivity assumption, not evidence that a 0.3 dex correction is an upper bound on the actual systematics. With fixed Ni at 8 wt%, changing Cr from 10 to 24 wt% (Fe complement) gives 13–28 nominal expanded exclusions; with an extra 0.3 dex shift the range is 4–20. This is an exploratory composition profile, not a new search for the best-fitting alloy. The 74/18/8 reference and half-iron threshold remain fixed.

## Conditional false-exclusion calibration

For each of the 31 Cr-detected stars, generate 50,000 synthetic fresh photospheric panels of Fe and Cr, including Ni when actually detected, at the least favorable half-iron boundary. Assume the remaining Fe contributes no Cr or Ni, so both true ratios equal half the reference ratios. Use each row's published positive abundance uncertainties as Gaussian marginal standard deviations in dex, with equicorrelation rho across elemental errors. The Fe draw is shared in both ratios. We deliberately omit upper limits from this calculation: their censoring/noise/selection model is not supplied. We do not add the extra upward envelope here; this diagnostic tests the original rectangular rule against a downward differential calibration bias. Repeat for twelve rho/bias settings (18.6 million conditional star-trials). Each setting samples independent synthetic error draws, not independent real stars.

| Model | Range of mean false-exclusion rates across four correlations |
|---|---:|
| Unbiased | 0.024–0.798% |
| -0.2 dex companion/Fe bias | 7.802–13.329% |
| -0.3 dex bias | 12.790–23.500% |

For independent errors, the rates are 0.441%, 11.926% and 21.764%, respectively. At a bias of -0.2 dex some very small formal error bars imply up to 100% false exclusion at one star. Underestimation of systematic error is therefore a central threat. For each setting analytic Gaussian marginal probabilities give lower/upper Fréchet bounds on the union of the two failure events; the Monte Carlo mean agrees with them within a conservative six-standard-error numerical tolerance. The simulations are conditional on the selected panel and assumed Gaussian errors. They give neither survey completeness nor actual frequentist error coverage. There is no population or technology prevalence claim.

## Natural alternative and settling

If every Cr atom initially comes with two O atoms (chromite) or two S atoms (daubréelite), let the respective lifetimes be tau_O, tau_S, tau_Cr. For mixtures of packets aged at most T chromium lifetimes, the surviving (O+S)/Cr number ratio cannot be smaller than the weaker of the two per-carrier minima:

    2 min[ exp(min(0,T(1−tau_Cr/tau_O))),
           exp(min(0,T(1−tau_Cr/tau_S))) ].

The proof is by nonnegative Cr-weighted averaging across packets. Other co-accreted O and S only raise the total. There is no positive lower bound for wholly unbounded packet age when either relevant carrier's companion sinks faster than Cr. Pulses with unknown lifetimes are unevaluable. This does not cover other Cr carriers, a time-varying mixing reservoir or radiative support. The resulting threshold never exceeds the fresh ratio of two when age includes zero.

Only six selected stars have all five necessary measurements or limits. Their most favorable expanded observed (O+S)/Cr upper ceiling is about 303, far too high to rule out the two-carrier construction. Three have the requisite timescales; applying the age-dependent threshold at one or three Cr lifetimes rules out neither carrier combination in any. The carrier check is a deliberately weak necessary exclusion criterion, not a demonstration of the parent material's mineralogy. The previous primary screen did not identify a joint lead.

## What a referee should assess

1. Validate the fixed idealized 74/18/8 mass template and the nonnegative inventory argument. It is a distinct template from earlier meteorite-calibrated processed-component searches; it is not a universal marker of industry.
2. Evaluate spectral/model systematics and upper-limit semantics before treating any individual exclusion as robust. The extra-offset and conditional-covariance tests quantify rather than eliminate that concern.
3. Confirm that the prospective analysis freezes all thresholds before opening the 477 reserved Gaia IDs. This is an internally held-out partition of the same literature compilation, not new spectra or data globally unseen by other researchers. The benchmark test requires independent review and registration before access.
4. Distinguish iron in the photosphere (fresh and finite packet histories) from the incoming iron budget (steady state). For a selected sample with unknown selection/measurement sensitivity, report the denominators for each constraint; do not estimate prevalence.
5. Require independent spectroscopy and comparison against additional natural Cr carriers before considering any candidate follow-up.

## Reproduce

Requires Python 3.12.16 and NumPy 2.3.5. Run from the parent white-dwarfs folder with the original archived pilot files present:

```sh
python readiness/stress_audit.py . /tmp/wd-audit
for f in offset-stress.csv composition-stress.csv carrier-settling.csv conditional-errors.csv; do
  cmp "readiness/$f" "/tmp/wd-audit/$f"
done
```

The code checks pinned SHA-256 digests for the three inputs, verifies every original per-object bound, confirms every analyzed Gaia ID is in the pilot partition, and has no network operation. A second clean run reproduced all four CSVs byte-for-byte. No raw catalog, new star measurements or held-out abundances are redistributed here. CSVs contain only derived aggregate results. The old pilot can still be reproduced exactly as before. See [the original notes](../Research-Note.md), [original plan](../plan.md) and [provenance](../partition.json).

The [concept draft](concept-draft.json) is a local draft in the published concept-field format, **not a sent answer**, not a registered test, and not verified against a current authenticated lease. Before submitting: verify linked identity and key on the authorized computer, current client, active leases, answer history and exclusive attempt markers; inspect the original-track unit, reconcile schema and references, and use the official authorized workflow once. No new desk answer or PR is recorded for this study in this addendum.

### Sources
- Williams et al. (2024), PEWDD, *A&A* 691 A352, [arXiv:2409.16046](https://arxiv.org/abs/2409.16046), Table 1 (number abundances, uncertainty/limit convention), section 4 (diffusion).
- Huang, Tao & Zhang (2026), [arXiv:2605.29811](https://arxiv.org/abs/2605.29811), Table A1; [journal record](https://doi.org/10.3847/1538-4357/ae742c). Their Ca-normalized siderophile template has Cr/Fe by mass about 0.027, compared with our deliberately Cr-rich 0.243 benchmark.
- SETI Commons related (distinct) [Bayes-factor re-fit question](https://seticommons.org/problems/fu-art-polluted-wd-processed-composition), which requests reproducing candidate evidence under differentiation models. This study is a one-sided iron budget with a different template, not completion of that task.
- Full source and mineralogy references are in [the original research note](../Research-Note.md#sources).
