# How GBT slew costs change an Earth Transit Zone forecast
**Final methods draft · 28 December 2026 UTC · simulated GBT schedules**

**Main result.** For these eight simulated GBT nights, the nearby-star list lost 20 of its 208 nominal slots when charged for the modeled two-axis moves and visibility. The retarded Earth Transit Zone list lost one. In the holdout, the median reply-to-independent incidence ratio required for retarded targeting to beat nearest fell from **0.337 to 0.211** under a log-uniform power model. At ratio 0.42, 95 of 512 paired scenarios switched from favoring nearest to favoring retarded. None switched back. This is a forecast from public calibrations and simulated populations. No radio observations, detections, reservations or prevalence measurements were made.

The result depends on the luminosity law, the sky sample and the choice of routing heuristic. At slope 2 and a low power floor the corresponding crossover was **40.33 to 35.82**, and present-day targeting beat the frozen retarded policy even under replies alone. In the development split the latter crossover against nearest disappeared altogether. Removing the contribution of Wolf 359 from those fixed lists restores a crossing. B combines a log-power selection weight with delayed visibility. Its steep-model loss cannot be attributed to light time alone.

**What r means.** Suppose one system per thousand has an independent transmitter. At r = 0.42, another 0.42 systems per thousand have transmitters that respond to seeing Earth transit, or 42 potential responders per 100 independent transmitters. This is a ratio of two hypothetical populations, before visibility, power, duty and beaming. The classes are disjoint, so r cannot exceed 999. We report algebraic roots separately from changes of ordering within that range.

The grouped holdout checks a procedure on a disjoint subset of the input frame. The sky had already been studied. Across test A/B/C, 200/183/185 selected IDs appear in [C-00067](https://seticommons.org/contributions/67) and 201/185/185 in [C-00466](https://seticommons.org/contributions/466). The same input frame informed earlier exploratory work. Neither the split nor the new dates provide an independent observational validation.

## Equal resources

Every alternative has 86,400 s, including 9,600 s setup across eight nights, with all idle time charged. The policies are A present apparent ETZ, B delayed reply score, C nearest, D random in B’s declination bins. The primary scheduler takes the shortest legal move among the first eight candidates passing the chosen azimuth branch and track guards. The scheduler checks only the closest allowed azimuth equivalent at intercept. It can miss longer feasible paths. The original split and every primary pointing remain frozen.

| Holdout | Systems | ON s | Change s | Idle s | Flat slots with insufficient change time |
|---|---:|---:|---:|---:|---:|
| A | 208 | 62,400 | 12,828 | 1,572 | 141/208 |
| B | 207 | 62,100 | 13,419 | 1,281 | 143/208 |
| C | 188 | 56,400 | 18,889 | 1,511 | 194/208 |
| D, seed 28100 | 194 | 58,200 | 17,196 | 1,404 | 200/208 |

The flat counterfactual keeps visibility and setup but charges 60 s per change. All moves tie, so priority order decides. Repricing those exact positions at their listed times takes 31,907 / 30,787 / 47,209 s for A / B / C against 12,480 s budgeted for changes. These are local shortfalls. Delaying the scans would also move the targets. Strict first-feasible routing with modeled movement costs fits 169 / 170 / 150, showing why simply applying a new overhead to the old order misses the scheduling response. For the primary log model the strict B/C median crossing is 0.154. Comparing flat to strict isolates time-dependent costs and the resulting change in opportunities. Comparing strict to the primary route adds the eight-candidate choice. No optimality claim.

A and B share 162 groups. B includes 12 outside A’s current membership pool, while 14 A visits have zero nominal delayed probability. C and B share one. Only 180 of B’s first 207 ranked groups enter its route. D fits 190–195 groups across 32 permutations. Aggregate declination total variation from B has median 0.0135 and maximum 0.0210. For the joint night-by-bin distribution, these become 0.0310 and 0.0397. D is conditioned on B, with different distances and counts. Its permutations do not represent independent skies. To compare equal counts in every block and bin, retain the first common number in each bin and charge all unused slots. This gives 189–195 paired visits per side. The matched B minus D pure-reply difference is 3.010 [2.639, 3.233] in the units below.

## Expected detectable systems per million allocated hours

Median [16th, 84th percentile] over 512 paired scenarios, holdout routes, slope 1, floor 10¹¹ W. The million-hour multiplier makes tiny conditional expectations readable. It does not extrapolate the survey to new systems. Null and reply columns each assume incidence 0.001, duty 0.1 and orientation 0.01. The middle column adds a disjoint response population with incidence 0.00042 to the null population.

| Policy or paired difference | Null | Ratio 0.42 | Pure reply |
|---|---:|---:|---:|
| A | 3.354 [2.938, 3.582] | 4.614 [4.054, 4.924] | 2.984 [2.630, 3.213] |
| B | 3.294 [2.865, 3.531] | 4.671 [4.067, 5.002] | 3.268 [2.856, 3.508] |
| C | 3.978 [3.973, 3.979] | 3.995 [3.991, 3.998] | 0.041 [0.039, 0.047] |
| D | 2.743 [2.213, 3.025] | 2.759 [2.219, 3.038] | 0.022 [0.011, 0.042] |
| A − C | −0.624 [−1.033, −0.396] | 0.617 [0.059, 0.928] | 2.939 [2.589, 3.170] |
| B − C | −0.683 [−1.108, −0.447] | 0.674 [0.074, 1.007] | 3.222 [2.812, 3.463] |
| B − A | −0.059 [−0.074, −0.051] | 0.052 [0.015, 0.087] | 0.264 [0.203, 0.334] |
| D − C | −1.233 [−1.766, −0.951] | −1.237 [−1.774, −0.958] | −0.020 [−0.034, −0.002] |

All machine-readable rates are **per hour**. Under the null, switching from flat to routed costs B 0.017 [0.016, 0.018] and C 0.424 [0.420, 0.425] per million hours. This differential explains much of the shift. At 0.42 B beats C in 87.1% of draws versus 68.6% flat, and beats A in 92.2%. At r = 0, C wins all primary log draws. If forced to pick between A and B alone their median crossover is 0.220 [0.158, 0.346].

## When the answer changes

Medians below condition on a forward reversal within the allowed range. All rows except the starred cell have 512/512 paired reversals. The comparison is entirely within this frame, separate from the published 50-hour experiments.

| Slope | Floor W | Flat B/C crossing | Routed B/C crossing | Median paired change |
|---|---:|---:|---:|---:|
| 1 | 10⁹ | 0.415 | 0.287 | −30.7% |
| 1 | 10¹¹ | 0.337 | 0.211 | −37.3% |
| 1 | 10¹² | 0.084 | 0.027* | −79.9%* |
| 1.5 | 10⁹ | 5.245 | 4.754 | −9.2% |
| 1.5 | 10¹¹ | 3.148 | 2.715 | −13.7% |
| 1.5 | 10¹² | 0.415 | 0.282 | −32.0% |
| 2 | 10⁹ | 40.33 | 35.82 | −10.1% |
| 2 | 10¹¹ | 13.02 | 11.13 | −14.5% |
| 2 | 10¹² | 0.863 | 0.684 | −20.8% |

*At the bright log floor only 177/512 draws have a positive routed crossing. In the other 335/512, B is already ahead at zero and stays ahead through 999. Thus the unconditional median forward switching point does not exist in this cell. A wins outright in 80.3%, versus zero flat. Nearby sources saturate the detection model, so concentrating scans on one part of the sky can beat spending extra time reaching bright nearby systems. In a post-plan check truncating A and B to C’s per-night visit count, both lose every null draw. This is a throughput effect. A null-optimized scheduler could exploit it without targeting ETZ stars.*

* **Precision.** For the primary log case flat 0.337 [0.246, 0.539] becomes 0.211 [0.129, 0.394]. Paired shift −37.3% [−47.5%, −26.9%], with Monte Carlo 95% bootstrap interval for that median [−39.1%, −36.1%]. Steep flat 40.33 [39.35, 43.19] becomes 35.82 [35.34, 38.96]. Paired shift −10.1% [−11.7%, −9.7%], numerical interval [−10.22%, −9.97%]. Only 53.5% clear the declared 10% threshold in that steep case.
* **Geometry.** Changing only the evaluation pole to fixed J2000 reverses the log reply B−A result to −0.084 [−0.100, −0.067] per million hours. The extra 1,000 yr jitter gives +0.190 [0.126, 0.257] and increases B/C to 0.240. With the steep model, nominal B−A is −0.194 [−0.327, −0.117] per **billion** hours even under pure replies. A/C crosses at 32.99. For steep B/C with jitter, 495/512 algebraic roots give 50.06 [40.63, 142.39]. Nine exceed 999, and 17 draws have no positive forward root. The attainable interval is **49.94 [40.58, 128.42] in 486/512 draws**. B never overtakes C on [0,999] in the remaining 26. Only 481/512 have both flat and routed switches. B remains ranked for the log model throughout.
* **Sample leverage.** Wider groups and rehashing give B/C 0.239 and 35.68. Development log B/C is 0.250 with a −36.9% shift. Development steep B loses to C even under pure replies in all 512 scenarios. Wolf 359 is in C and A but absent from B. Removing its yield without replacement restores B/C 26.12 [25.95, 27.04]. This post-plan check exposes sensitivity to a single system. Holdout and development each receive a full separate budget.
* **Sensitivity.** Fixed SEFD anchors move the log crossing from 0.178 to 0.232. Using 292 effective seconds gives 0.213. A severe drift penalty gives 0.512. An illustrative post-plan elevation penalty gives 0.224 and steep 34.91. Reducing common duty tenfold scales rates tenfold. With replies always aimed at Earth the required incidence ratio falls a hundredfold. None of these scenario frequencies estimates actual incidence.
* **Decision.** Under the primary low-drift assumptions, choose nearest for an ETZ-independent population and the delayed route at ratio 0.42. A nearly ties B relative to the uncertainty in the population. Under the steep low-floor model even 33 is below the median B/C crossover. Verify sensitivity by elevation and real move logs before allocating time. Use an untouched set of systems and windows for external validation.

## Retrospective robustness after the audit

We fixed 12 additional hash partitions before generating new rankings, then rebuilt A, B and C for each development and test subset under both clocks. All 156 additional alternatives, including the separate Wolf group reassignment, balance their time budgets. The 78 routed alternatives passed the modeled movement and tracking checks. Of 16,224 flat visits, 12,187 allowed insufficient time for the listed move. The frozen results above were never replaced. **How to read the shift.** For each scenario where delayed targeting B starts behind nearest C and ends ahead under both clocks, compute **routed crossing ÷ flat crossing − 1**. A negative value means B overtakes C at a lower response ratio. Take the median within each partition, then the median of the contributing partition medians. Each contributes equally. Pooling individual qualifying steep test draws would instead give −12.0%. The separate quantity change_BC is the routed B−C rate difference minus the flat B−C difference at a specified r. It can be positive even when the crossing rises.

Each cell summarizes up to 12 partition medians [16th, 84th percentile across medians]. Each threshold uses its own qualifying scenarios. A reversal requires opposite strict signs at zero and 999. Ties at either endpoint, always winning, never winning and roots beyond the cap do not qualify. The shift excludes routed-only, flat-only and neither-switch cases. No missing value is replaced by zero or 999. Counts in the second column are contributing partitions for flat threshold, routed threshold and paired shift, in that order.

| Subset and power | Contributors out of 12 | Flat threshold | Routed threshold | Paired relative shift | Both switch | No routed switch |
|---|---:|---:|---:|---:|---:|---:|
| Test log | 12 / 12 / 12 | 0.335 [0.332, 0.341] | 0.221 [0.202, 0.228] | −34.4% [−41.1%, −30.2%] | 6,144/6,144 | 0 |
| Development log | 12 / 12 / 12 | 0.403 [0.388, 0.410] | 0.262 [0.239, 0.289] | −33.9% [−39.8%, −30.2%] | 6,144/6,144 | 0 |
| Test steep | 12 / 12 / 12 | 276.2 [178.8, 670.1] | 218.4 [124.7, 429.6] | −15.2% [−41.6%, −5.3%] | 3,434/6,144 | 2,348/6,144 |
| Development steep | 11 / 12 / 11 | 34.79 [29.25, 39.45] | 32.28 [28.19, 35.91] | −5.6% [−13.2%, −4.5%] | 5,632/6,144 | 0 |

For steep development, only 11/12 partitions contribute flat medians and shifts. Trial 12 has 512 routed-only switches, zero eligible pairs and zero valid shift bootstraps. The other 11 development partitions have both switches in all 512 draws. For steep test there are 1,937 cases without a positive routed root and 411 above 999. For flat test those counts are 2,218 and 490. Both switch in 3,434, routed only in 362, flat only in 2 and neither in 2,346. Trial 4’s median paired shift goes the other way at +4.2%. At r = 33 all 407 steep test switches from C to B come from trial 7 alone. In contrast the log threshold falls in every test partition by 28.0% to 43.5% at the median. At r = 0.42, 1,065/6,144 log test cases switch from C to B and none from B to C. These dependent counts describe the selected grid, with common draws and overlapping stars.

**Numerical precision.** Using 500 paired bootstrap replicates, the central 95% limits for the test median shifts are −36.00% to −33.22% for log and −15.45% to −14.85% for steep. For development they are −35.44% to −32.88% and −5.58% to −5.57%. All four summaries have 500 valid replicates. The original steep development comparison and steep development trial 12 have no paired switch and hence no per-partition precision interval. Each other scheduled comparison has 500 valid replicates. The bootstrap resamples scenario indices shared by the schedules and partitions, keeping these stars, observing windows and assumptions fixed. The limits measure simulation precision only. The wider bands in the table describe variation across overlapping partitions. Neither estimates uncertainty about the actual prevalence, luminosities or behavior of transmitters.

## Wolf 359 on fixed lists and after rerouting

**Why the steep thresholds move.** Wolf 359 at 2.41 pc shares an angular group with a projected source at 53.14 pc whose smaller ID sets the split. In all, 576/8,574 groups span more than one pc in inferred distance. These are proxies for distinct pointings and likely multiples. In original development Wolf accounts for median 58.9% of C and 42.0% of A steep reply yield. In the 10 additional test partitions containing Wolf, C and A always include it and B always misses it. The routed steep crossing is absent in 2,348/5,120 cases. Among the two test partitions without Wolf, all 1,024 cases cross. In the two new development partitions with Wolf, routed B also includes it. No causal inference follows from comparing these unequal subsets.

**Fixed routes, no Wolf yield.** Keep every pointing, movement and second charged, but set both modeled contributions from Wolf 359 to zero on every schedule. Do not select a replacement. Across the 12 additional test partitions, the median shifts change from −34.4% to **−35.1%** for log and from −15.2% to **−8.7%** for steep. All 6,144 pairs then qualify under each model, so the steep comparison changes both the yields and which draws contribute. Trial 4’s steep shift moves from +4.2% to −3.0%. For the development partitions the corresponding shifts without Wolf are −33.9% and −6.8%, with all 12 contributing. On the original development lists, removing Wolf gives a steep crossing of 26.12 [25.95, 27.04] in place of no reversal.

**Reassigned group and rebuilt routes.** Trial 13 moves the entire Wolf group from the original development subset to test, holds every other assignment fixed and reruns the scheduler. Test shifts are −39.1% for log (512 pairs) and −2.2% for steep (335 pairs, 8 flat only and 169 neither). The steep development crossing becomes 26.13 [25.95, 27.04] in 512/512 draws. In test it becomes **222.97 [203.86, 303.21] in 335/512**. Of the other 177 test draws, 136 lack a positive root and 41 exceed 999. The all-draw interval runs from 209.44 at the 16th percentile through 267.95 at the median to no forward switch at the 84th percentile. This intervention differs from removing its yield with unused time on unchanged lists. Neither intervention replaces the frozen split or its failure cases.

See [methods and sources](METHODS.md), [retrospective specification](RETROSPECTIVE.md) and [rerun instructions](README.md).
