# What the statistics justify

## Reconstruction

Use one numerically smallest eligible KOI per KIC. Verify the per-KOI transit count, discard duplicate orbit pairs, the joint 10,10 placeholder, invalid depths or errors, nonpositive errors, f_TPV flags and nonzero Out or Over values. Keep blocks numbered floor(N/32) with at least 16 measurements and hosts with at least six such blocks. Split chronologically after floor(B/2). Within a block residualize both data and each of 32 cyclic shifts of the fixed word against a constant, orbit within block and parity. Normalize each residual column to length one, returning zero for norms at most 10⁻¹².

For each shift take the smaller of the two half sums of cosines scaled by the square root of the respective block count. Take the largest score, first shift on ties. At that phase require a positive pooled coefficient and higher pooled explained sum of squares than any single global sinusoid, then require each of 15 separate within-block sinusoid removals to retain a score above the floor. Also beat all 105 global harmonic pairs on explained sum of squares. Harmonics are integer cycles 1–15 per 32 orbits. The extra check removes 5, 11 and 13 jointly within each block. All these comparisons retain the original winning phase. They are filters, not independent significance tests.

The historical reference uses 19,999 sets of independent block offsets with NumPy default_rng(20261220) in sorted host order. Each draw takes the maximum over all hosts and phases before the vetoes. For an observed score s, the intended plus-one criterion is at most 199 null scores at least s. That is equivalent to **s strictly greater than the 200th largest value**, even if there are ties. Equality at the cutoff fails. For this run, 200 reached the cutoff and 199 strictly exceeded it. The code checks both unrounded and deliberately tied scores.

## Why rotations fail as a general null

Rotating the score vectors is exact under a distribution invariant to arbitrary separate block rotations. The physical no-beacon hypothesis does not imply that symmetry. Consider a full block of independent equal-variance centered Gaussian measurements. Write P for the residual projector, z_s for its normalized projection of shift s and r for the normalized projected noise. The covariance of two scores is z_sᵀ z_t / 29 by isotropy in the residual space. Yet the lag-eight correlations for (0,8), (1,9) and (9,17) are 0, +1/84 and −1/84. Projection has broken translation invariance before gaps or colored noise enter. This counterexample invalidates the general proof of calibration. It gives no specific inflation factor.

The word has zero moments of order 0–4 and fifth moment −122880 at its aligned origin. Just 9 of 433 retained blocks are complete. On the other 424, the maximum absolute residual cosine for the aligned code against a centered fourth power is 0.330, increasing to 0.393 across phases. Directly removing powers 0–4 plus parity annihilates the fourth power to within 2 × 10⁻¹⁴ in norm. This diagnostic does not silently add a polynomial veto. See [the block results](report/drift.csv). The harmonics 11, 13 and 5 carry 45.90%, 24.13% and 13.11% of the full word’s energy, respectively. Filtering these is costly.

## What the simulations test

For each host keep actual times, orbit numbers, quoted errors and flags after selection. Divide noise by its quoted error. Construct a sum of independent unit-variance white noise, Gaussian exponential noise of correlation length four orbits and a shared normal calendar offset for floor(tn/93), with variance weights 0.50, 0.25 and 0.125. Add a sinusoid of peak 0.50, random initial phase and a single uniform frequency in [1.5,15] cycles per 32 orbits. This adds 0.125 marginal variance. The calendar term is a stress proxy, not actual quarter boundaries. The time baseline and integer orbit gaps remain intact. We do not fit this law to the data.

Use seed 12262026 with separate calibration and validation streams. Assign minus infinity to hosts failing the positive and pooled power checks. Otherwise the score is the minimum of the original peak and all required scores after removals. Use the family maximum. Scores at or below 0.20 can be skipped since the strict cutoff is constrained to be at least 0.20. In both experiments the 200th largest calibration maximum exceeded 0.20. Both thresholds are fixed before applying them to validation catalogues, including injections.

If events were independent, writing d_i and q_i for the probabilities of any pass when occupied and empty, the zero-pass probability at occupancy fraction f would be

$$
\prod_i [(1-f)(1-q_i)+f(1-d_i)].
$$

We avoid that independence assumption. Simulate both states of each host with common noise and one uniform injected phase per occupied host. Decisions factor by host conditional on the generated observations and fixed cutoff. A random permutation per simulated catalogue gives a uniform subset of each size k by taking prefixes. This preserves the shared calendar noise and false passes on empty hosts. For each k construct a one-sided Clopper–Pearson upper bound U_k on the chance of zero passes with error 0.005/37. The union bound does not require independent k values. Replace U_k by the maximum for indices at least k. This nonincreasing majorant permits safe inversion even with nonmonotone recovery.

For independent equal-probability occupancy, mix the majorant with Binomial(36,f) weights. If no pass is observed, return its 0.045 crossing, or 1 if the upper bound is still above 0.045 at f=1. Otherwise return 1. The 0.005 simulation allowance plus 0.045 zero-event risk gives nominal 95% coverage **only inside a correctly specified frozen model** for one preselected rule. No joint confidence across model choices, and no inference about a population from this pilot. The simulator does not perform transit extraction, flagging or upstream refitting.

## A test against any five grid frequencies

For a host and phase, let the null be a union of regressions with arbitrary block intercept, slope and parity plus up to five global sine/cosine pairs from the 15 frequencies. Enumerate all 3,003 size-five subsets, which cover the smaller models too. Assume Gaussian noise with covariance equal to an unknown common scale times a specified shape. We examine two shapes separately. Both scale by the row errors on each side. One uses identity correlation. The other uses 0.5 identity, 0.375 exponential correlation of length four orbits, and 0.125 membership in the same 93-day bin. This is a distinct test from the simulation generator.

Whiten by the chosen shape and project out the nuisance columns for subset S. Let z be the normalized residual code, y the residual data and ν the number of points minus 3B minus 11. The one-sided statistic is

$$
T_S=\frac{z^\mathsf{T}y}{\sqrt{(\|y\|^2-(z^\mathsf{T}y)^2)/\nu}}.
$$

Use a positive one-sided t critical value with tail 0.01/(36 × 32). Require every subset to clear its threshold, at the historical winning phase, in addition to the historical gates. At least one covering regression is valid under the stated union null. Passing all implies passing that valid one. Thus there is no factor of 3,003. Bonferroni over all 1,152 host-phase possibilities covers winner selection without requiring independent hosts. This argument assumes fixed masks, full rank, positive residual information, correct covariance shape up to scale, and a fixed test. It does not justify tuning on the same data or selecting whichever covariance gives a match. A future family would need its own multiplicity count.

Adding amplitude A of the exact template increases its numerator by A times the residual code norm and leaves the denominator unchanged. This permits exact phase recovery calculations. For a nuisance injection on a known set of grid frequencies, its contribution vanishes for every covering subset. For each phase minimize the unmodified T over just those covers, then maximize over phases and divide by the critical value. A value below one certifies that no amplitude or phase on those frequencies can pass on that host with its fixed noise. The largest ratios across hosts for 11+13, 5+11+13 and 5+7+9+11+13 are 0.2931, 0.4107 and 0.7793 or less in the diagonal test. They are below 0.263, 0.408 and 0.692 in the correlated test. Direct QR checks verify the selected high-power subset independently of the Gram computation.

## Challenges and stop rule

Use two cosines of peak 0.05 at k=11,13 and all 32² phase pairs per host. For aligned challenges set equal wave amplitudes for combined RMS 0.05 on a complete grid, use the code DFT phases and all 32 translations. For the six-wave problem add k=3 to the five frequencies, then separately detune all six by 0.01 cycles per 32 orbits, keeping phase continuous in absolute orbit number. Detuned RMS is nominal. Also test all 32³ independent phases for 5,11,13 on six complete noiseless blocks. At the transferred historical cutoff 5,940/32,768 pass all original checks and zero pass the extra removal.

Stop at screening. A survivor would require a separate frequency and stellar rotation assessment, false-positive controls on unrelated stars of similar cadence, injection before light-curve fitting, timing and duration tests, and blinded SAP versus PDCSAP checks. Do not claim the rule recognizes engineered signals. The six-wave and continuous-frequency cases are explicit limitations.
