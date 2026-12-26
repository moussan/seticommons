# A paired-gas test for vented CO₂ splitting

This is an exploratory, post-literature analysis. The original [checkpoint](../mars-oxygen-checkpoint/) marked early Mars years for development. The 50% target, statistical method and stress tests were developed for this analysis, without preregistration. The numerical thresholds are design calculations conditional on assumed error envelopes.

## 1. Matched measurements

The source is [Trainer et al. (2019), JGR Planets 124, 3000–3024](https://doi.org/10.1029/2019JE006175), Table 1, Figures 7b, 8 and 13a, Table 3 and sections 2.1.1 and 3.2.3. [INTA hosts the authors’ article](https://api-digital.inta.es/api/core/bitstreams/d04d68b4-1001-4370-989f-4aac740c2c2d/content) under the attribution and noncommercial terms stated there. The publisher notes a May 2023 correction. Its acknowledgments identify a sol 45 REMS plotting issue in supporting figures S6c, S7c and S8. Those figures and the REMS pressures play no role here. The [data record](https://doi.org/10.7910/DVN/CVUOWW) is marked CC0 in [DataCite metadata](https://api.datacite.org/dois/10.7910/DVN/CVUOWW). The linked table was unavailable during this analysis. No claim of direct table verification is made.

The version checked by [extract.py](extract.py) is identified by its content hash. Coordinate details in the script refer to this PDF only. The file is fetched as a whole. Analysis selects MY31 and MY32 series before matching. No individual later-year values enter any result. Each TID contributes one point, even when SAM performed two ingestions.

1. In the vector paths, select the two early color series and marker shapes. Pair each marker center with its vertical error bar by horizontal position. Map axes linearly using labeled tick locations. The y coordinates of tick pairs in PDF points are 349.827 and 413.501 for oxygen (2,000 and 1,000 ppm), 107.958 and 215.185 for CO (1,000 and 200 ppm), and 207.584 and 292.448 for Ar and N₂ (30,000 and 20,000 ppm).
2. Require 6 and 5 symbols per gas. Sort by solar longitude within each year and check against each TID’s first ingestion. The largest absolute deviation is 0.046° or less. The first ten experiments form the main sample. Sol 830, TID 25232, is flagged by the paper as the beginning of a CO anomaly. It is included only as a sensitivity check.
3. Check recovered O₂/Ar against the separately rendered black squares in Figure 13a, matched by sol. The largest discrepancy is 0.000407 in the absolute ratio. This checks oxygen and argon jointly. It gives no independent check of CO calibration or uncertainty. The code’s cross-plot tolerance is a reproducibility guard chosen after inspection.
4. Use the larger center-to-end distance of each error bar. The O₂ bars can be asymmetric. Add reading allowances of 10, 5, 25 and 100 ppm for O₂, CO, Ar and N₂ respectively, both as bounded center errors and separately as padding on bar lengths. These deliberately exceed typical coordinate rounding. They are assumptions, not statistical estimates or guaranteed bounds on a transcription error. The CO results also assume the Figure 8 bars are suitable measures of scatter. Table 3 supplies the alternative scales below.

The archived table, different published data reductions or a fully documented calibration could supersede any plot-derived number. CSV precision supports computation only.

## 2. Conservation inequality

For each sampled air parcel, let O, C and S be total O₂, total CO and the part of O₂ from a particular splitter. All are mole fractions in the same units. Splitting two CO₂ molecules produces two CO and one O₂. Suppose the retained source CO is at least 2rS, with r positive and at most one in our examples. The parameter is a floor on *relative* survival after release, mixing and loss. A co-transported, fully vented source with equal survival has r = 1. Nonnegative other CO gives

$$
C \ge 2rS.
$$

The inequality survives any common nonnegative average. It does not require a photochemical equilibrium or constant natural background. Within each TID, let a and b be the normalized weights used for O₂ and CO across ingestions, with a ≤ Kb componentwise. If oxygen includes an ingestion missing from CO there need not be a finite K. For fixed weights with a common support,

$$
S_i=\sum_j a_{ij}S_{ij}\le K\sum_j b_{ij}S_{ij}\le K C_i/(2r).
$$

Define F as the sum of the reported-weight source oxygen over TIDs divided by the sum of total oxygen measured with the same oxygen weights. Equal TID weights give

$$
q=\frac{rF}{K}\le\frac{\bar C}{2\bar O}.
$$

F is a ratio of sums in a specific sample, not a time average of local percentages. We do not know the within-TID weights or a defensible retention floor. The results at r = K = 1 are a benchmark. If the reduction weights depend on noise, the following error assumptions must hold conditional on that weighting. The [retention grid](retention.csv) also inflates the upper limit by (1+b)/(1−b) for calibration gains between 1−b and 1+b on true gas amounts. At matched weights and equal survival, symmetric gain uncertainty of about 12.35% can erase the plotted-bar exclusion.

## 3. A one-sided bound with unknown dependence

For each gas g, model the observed mean as its true mean plus a centered error and a bounded reading bias of magnitude at most d_g. Let S_g bound the standard deviation of the centered mean error. Use fixed upper standard deviations s_gi for each observation. The **bars** model takes the enlarged half-bars as those upper bounds. The **table_floor** stress model uses the larger of those or 18%, 6.1%, 2% and 3.2% of the respective O₂, CO, Ar and N₂ readings, based on Table 3. Treating fitted error bars or typical percentages as fixed valid upper bounds is an assumption. If they are unreliable, coverage need not hold.

For n experiments and an assumed upper bound ρ between 0 and 1 on pairwise error correlations across sessions within each gas, a sufficient variance bound is

$$
S_g^2=\frac{(1-\rho)\sum_i s_{gi}^2+\rho (\sum_i s_{gi})^2}{n^2}.
$$

The worst case ρ = 1 permits arbitrary dependence. For nonuniform weights at ρ = 1, use the corresponding weighted mean of s. No cross-gas independence is needed. For a fixed true q, the contrast 2qO − C has nonpositive true mean and standard deviation at most 2qS_O + S_C by the triangle inequality. The one-sided Cantelli inequality at z = √19 bounds the upper-tail probability by 1/(1+z²) = 0.05. Rearranging that **single** contrast gives

$$
U=\frac{\widehat C+d_C+zS_C}{2(\widehat O-d_O-zS_O)}.
$$

Here hats denote observed means. If the denominator is nonpositive there is no limit. With probability at least 95% under the fixed model, q ≤ U. Thus F ≤ min(1,KU/r). This inversion needs no scan over q, and does not combine two separate 95% intervals. The Gaussian comparison uses z ≈ 1.645 and requires a Gaussian contrast. Tables give raw U values even above one to show weak constraints. These are pointwise sensitivity calculations, not simultaneous guarantees over post-selected models.

For the half-share benchmark, the relevant measured contrast after reading allowances is 945.87 ppm. Dividing by √19 gives 217.00 ppm, the required upper standard deviation for this contrast. The bars imply S_O + S_C ≤ 164.33 ppm, leaving 229.55 ppm for additional adverse differential bias at the same threshold. A common 32.05% inflation of both standard deviations removes the exclusion. With the typical floors the sum can reach 332.45 ppm. The 0.3575 correlation threshold is where this particular sufficient bound runs out, not where a physical change occurs.

## 4. Why a seasonal source is still ambiguous

Now assume common weights across gases, a *constant* relative retention r, and nonnegative background ratios B and D of O₂ and CO to argon A. Let Q vary over experiments, representing the retained source O₂ mixing ratio.

$$
O=BA+Q,\quad C=DA+2rQ,\quad Q\ge0.
$$

Eliminating Q gives the invariant (C−2rO)/A = D−2rB. For a trial multiplier t, form nonnegative boxes of half-width d + t s for each gas. Use the minimum and maximum of the numerator, and divide each by the correct end of the positive Ar interval for its sign. This construction uses the same denominator for both gases. The model fits if the resulting intervals have a common value h. Necessity follows by substitution. For sufficiency take B = max(0,−h/(2r)), D = max(h,0). Every selected nonnegative point with this h permits Q ≥ 0.

[seasonal.py](seasonal.py) bisects the smallest t giving an intersection. [check.py](check.py) independently tests feasibility just above and below each paired threshold by solving linear programs in coordinates scaled by 20,000/A. With the plotted scales and r = 1 the paired threshold is 1.569. A model with constant oxygen/argon and unconstrained CO reaches 1.723. Constant nitrogen/argon gives 0.359 and constant CO/Ar needs 3.264. These are distances to consistency, **not significance levels**. The two models have different freedoms and neither identifies an origin.

The two [explicit constructions](examples.csv) at t = 2 use the same ten experiments but can choose different true values in the same uncertainty boxes. The paired example assigns half the minimum fitted CO/Ar to native CO. The oxygen-only example allows native CO/Ar to vary. Neither construction is unique. No change in MY33 is tested.

## 5. Calibration and power checks

[analyze.py](analyze.py) uses NumPy PCG64 with seed 262612, 200,000 draws per condition and common random numbers across rules and scales. The synthetic true oxygen mean equals the measured mean. True CO equals twice the tested source share times oxygen, leaving no other CO. This favors finding an exclusion when the share is small. All trials take the most adverse allowed digitization direction for rejecting the half-share boundary. Power means the probability of excluding a half share when the simulated share is smaller. It is not the probability of detecting a source.

The scenarios include independent normal errors, a single normal error with opposite signs across gases and perfect dependence over time, and standardized two-point errors with adverse-tail probability 0.049 or 0.20. The latter assign values √((1−p)/p) and −√(p/(1−p)) with probabilities p and 1−p. We also double the normal scatter or add unmodeled differential bias of 30% of the mean O₂, separately. These last two violate the stated nominal error model. At the plotted scales, the 20% skewed-tail challenge produced 19.92% false exclusions for the Gaussian rule. A few successful simulations cannot validate a calibration assumption.

The unresolved risks include the large O₂ background correction and CO₂ fragmentation in the CO channel. Trainer et al. estimate that just 15% of a relevant mass-12 signal came directly from CO in one early experiment. Without validated calibration, covariance, common weights and a retention floor, the data support no unconditional rejection and no technological attribution.
