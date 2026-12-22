# Metals without their minerals

**Independent exploratory SETI pilot · 20 December 2026 · [@moussan](https://github.com/moussan) · Analysis and writing assisted by GPT-6.**

The [local plan](plan.md) preceded inspection of the selected rows. The pilot was conducted independently of the SETI Commons desk. It has no external preregistration or peer review. Sensitivity tests beyond the plan are labeled below.

**Result.** Of 37 white dwarfs with usable iron and chromium data, 25 had too little chromium for the benchmark alloy to supply half of the observed iron even after expanding the measurement errors. Only six had sufficient data for the full five-element test. None passed.

![Iron ceilings across 37 white dwarfs. At the half-iron line 33 nominal, 25 expanded and 13 stressed ceilings exclude the model.](iron-bounds.svg)

[Object-level results](bounds.csv) · [Reproduction instructions](README.md) · [Synthetic controls](simulations.csv)

## Hypothesis

A large, processed metal reservoir disrupted around a white dwarf might deliver a chromium-rich, oxygen-poor and sulfur-poor Fe–Cr–Ni component. Could this material supply at least half of the iron currently observed? Can ordinary minerals with the same metal inventory be excluded? These are separate questions.

The benchmark is deliberately narrow. Use an ideal 74% Fe, 18% Cr and 8% Ni by mass, with no other constituents. Real 18/8 steels vary and may contain other elements. This composition is an Earth analogue chosen for its quantitative predictions. It makes no assumption that another civilization would share our metallurgy.

An illustrative steady total supply of 100 million grams per second for 100,000 years deposits 3.16 × 10^17 kg before settling. In a blend with CI material containing 18.5% Fe, the benchmark supplies half of all incoming Fe at just 20% of the total mass. In that example the benchmark alone would require about 6.3 × 10^16 kg, equivalent to a sphere of radius 12.3 km at 8,000 kg per cubic metre. This is a scale argument. No mass or duration is inferred for a particular star.

## What distinguishes the test

Huang, Tao and Zhang already studied processed chemical mixtures in white dwarfs. Their main template has log10 mass ratios to Ca of 0.788 for Cr, 2.359 for Fe and 1.172 for Ni. Hence Cr/Fe by mass is 10^(0.788−2.359) = 0.0269. The benchmark here is 18/74 = 0.2432, about nine times higher. This pilot uses a one-sided Fe budget, allows an arbitrary nonnegative background and tests what other atoms two specific natural mimics would require. Prior work on white dwarf chemistry, metal templates and natural differentiation is essential context. Global priority for this combination has not been established.

## The iron budget

Use number ratios throughout the selection. Define A_X as the tabulated logarithmic abundance relative to the dominant atmospheric element, R_X = 10^(A_X − A_Fe), and r_X as the corresponding benchmark ratio computed from mass fractions divided by atomic masses. This gives r_Cr = 0.261249 and r_Ni = 0.102862.

Let f be the fraction of measured iron atoms supplied by a freshly mixed component. Other debris cannot subtract atoms. As a result R_X ≥ f r_X for each element X that the component supplies. The largest allowed fraction from elemental inventories is

    U = min(1, R_Cr / r_Cr, R_Ni / r_Ni).

Omit an unavailable constraint. The threshold f ≥ 0.5 needs Cr/Fe ≥ 0.130624 and Ni/Fe ≥ 0.051431. A value of U = 1 means the measured elements set no stronger ceiling. A value of U = 0.2 means the model cannot supply more than 20% of the iron under the assumed conditions. Neither is an estimated abundance of artificial material.

Use Gaia IDs as strings. The primary run counts distinct identified objects and selects one publication/model per object by the rules in plan.md. Do not combine abundances from different analyses. Errors coded −1 denote upper limits and zero denotes poorly constrained measurements. A blank does not constrain an abundance. For the expanded bound, replace A_X by A_X + 2 e_X for detections and A_Fe by A_Fe − 2 e_Fe. Keep each published upper limit fixed. This is a rectangular sensitivity range. Different studies treat systematics differently. The range has no population-wide or individual confidence level. Underestimated errors, unresolved blends, magnetic line splitting, choice of atmospheric model and inter-study offsets may move a result. The separate stress calculation doubles both ratios again.

## Settling

Consider an initially mixed packet of age t. In a constant, well mixed reservoir with linear independent exponential sinks of timescale tau_X, its surviving ratio is r_X exp[t (1/tau_Fe − 1/tau_X)]. For any collection of such packets, their total ratio is the average of these values weighted by the surviving iron in each. For 0 ≤ t ≤ T tau_Fe, a conservative factor multiplying r_X is therefore

    L_X(T) = exp(min(0, T (1 − tau_Fe / tau_X))).

Use R_X / (r_X L_X) in the ceiling. Different elements may attain their minima at different times. Taking separate minima is conservative. For essentially continuous supply over many sinking times, the factor is tau_X / tau_Fe and the resulting ceiling concerns the fraction of incoming iron. Computations use a constraint only if both times are positive in the same row. No attempt is made to impute settling times or to correct for radiative support, nonuniform mixing or changes of convection-zone mass.

With reported times the planned one-lifetime model excludes 12 of 21, and the continuous model also excludes 12 of 21. The following age and modeling stress tests were added after the primary analysis. Allowing three iron lifetimes leaves 12 exclusions. Reducing each companion-to-iron lifetime ratio by 20% leaves 11 exclusions at one lifetime and 6 at three. With completely unbounded ages, elements sinking faster than iron lose their bound. At the published times, 16 of the 21 retain a finite constraint and six of those 16 exclude the benchmark at the half-iron threshold. After the 20% change, only one of 21 retains a finite constraint and it does not exclude the benchmark. These numbers illustrate sensitivity to the adopted model.

## Natural mimic and selection

For 18 g of Cr, either FeCr2O4 or FeCr2S4 contributes 9.6662 g of Fe. The remaining 64.3338 g Fe and 8 g Ni can be supplied by metal containing 11.06% Ni by mass. Oxygen adds 11.0771 g for the chromite case or sulfur adds 22.1970 g for the daubréelite case. Any mixture of the two minerals supplying all chromium contributes two O or S atoms for every Cr atom. Other material only increases (O+S)/Cr, assuming the initial inventories survive together. This is an exact constructed degeneracy in the three metals, with no claim about how often this combination occurs in nature.

The pilot lead rule requires actual detections of Fe, Cr and Ni, both central metal ratios within a factor of two of the benchmark, and an expanded upper (O+S)/Cr below two. Both O and S must have a usable detection or limit. Take each numerator high and Cr low in number space. The metal window is a narrow follow-up choice. Its upper edge is not a necessary condition for the iron budget. No result met this rule. Six objects had the required five-element coverage. Those data cannot reject the two-mineral explanation.

Metallic Cr, chromium nitride, other sulfides and other chromium oxides can evade this restricted test. Time-dependent enrichment, terrestrial contamination of spectra, line misidentification and different element sensitivities require separate checks. A low (O+S)/Cr would motivate new measurements. It would not establish manufacture.

## Additional diagnostics after selection

Of 37 objects, 9 had multiple eligible analyses. Demanding exclusion in every eligible row gives 24 exclusions. Accepting any eligible row gives 26. LHS 2534 and Ton 345 account for the differences. With the original row choices, chromium alone supplies all 25 expanded exclusions. The four central cases left unconstrained at the 50% threshold all had only Cr upper limits. No positive detection can be inferred from a high ceiling.

For a dilution calculation I used the 2009 CI chondrite composition in Table 3 of Lodders, Palme and Gail. In ppm by mass the five values are Fe 185000, Cr 2650, Ni 10800, O 459000 and S 53500. A mixture with fraction f of iron atoms from the benchmark has ratios R_X = f r_X + (1−f) c_X where c_X is the meteorite number ratio to Fe. Oxygen and sulfur in the benchmark are zero by definition. For equal log abundance errors e, the expanded (O+S)/Cr at the true central values equals

    10^(4e) (1−f) (c_O + c_S) / ((1−f) c_Cr + f r_Cr).

The factor represents the upper and lower shifts of two errors each. To beat a ratio of 2, the composition must be extremely metal-rich. The boundaries are 94.59% of the iron with perfect measurements and 98.59% at 0.15 dex. This applies to this oxygen-rich background only.

The synthetic experiment has 320,000 complete abundance panels. Each panel assumes independent Gaussian errors in the five log abundances, one common Fe draw for both ratios, no censoring and fresh mixing. The natural control splits chromium equally between the two mineral carriers and includes enough metal to match both reference ratios. For errors of 0.15 dex, only 1 out of 10,000 controls passed the full rule, while 7,387 passed the metal screen alone. At a true 50% alloy share, 11 out of 10,000 were incorrectly excluded by the expanded iron budget. These are illustrative performance checks under specified assumptions. At high alloy fractions O and S would be especially hard to measure, so the simulations should not be used as survey completeness estimates.

## Proposed held-out test

The split uses SHA-256 of the terminal decimal Gaia ID encoded as ASCII, taken as a big-endian integer modulo three. The pilot used remainders 1 and 2. The data preparation script checked the complete public file hash and streamed the split. It did not analyze the abundances of the 477 IDs assigned remainder 0. Publications and models may be common to both sets. Keep that subset sealed until the test is registered and independently reviewed.

Apply the same record selection, temperature cut, errors, ranking, metal window, carrier threshold and ceilings to that group alone. Never pool it into the pilot. Primary outcomes are the count below 50% at the expanded fresh ceiling, the number evaluable under each settling model and the count of joint leads. Publish all denominators. If none have sufficient coverage, report an unevaluable test. No joint lead with usable coverage means only that this screen selected none. The hard constraints are the individual conditional ceilings. Do not infer a universal event rate from a selected literature sample.

If a lead appears, inspect all available analyses, require a second independent spectrum with measurable O, S, Cr, Fe and Ni, and model the parent ratios under multiple plausible sinking histories. Test for other carriers including reduced chromium and constrain nitrogen if possible. A surviving anomaly must then be compared with geological and atmospheric alternatives before making any interpretation.

## Sources

- [Williams et al. (2024), PEWDD, Table 1 and diffusion discussion](https://arxiv.org/html/2409.16046v1)
- [PEWDD snapshot used in this work](https://github.com/jamietwilliams/PEWDD/blob/023dba3176ac367c6cf2b5968847a80d79e3c594/PEWDD.csv)
- [Huang, Tao and Zhang (2026), earlier chemical SETI search and Table A1](https://arxiv.org/html/2605.29811v1)
- [British Stainless Steel Association, 18/8 convention](https://bssa.org.uk/bssa_articles/cutlery-stainless-steel-grades-18-8-18-10-and-18-0/)
- [Doyle et al. (2023), Table 3, Gaia J1922+4709 abundances](https://arxiv.org/pdf/2303.00063#page=9)
- [Meteorite mineralogy and oxidation states](https://pmc.ncbi.nlm.nih.gov/articles/PMC8942946/)
- [Meteoritic chromium nitride](https://www.nature.com/articles/physci233113a0)
- [Buchan et al., natural core and mantle differentiation](https://arxiv.org/abs/2111.08779)
- [Effects of stellar physics on inferred compositions](https://academic.oup.com/mnras/article/544/2/2098/8296950)
- [Lodders, Palme and Gail (2009), CI composition, Table 3](https://www.ucolick.org/~woosley/ay220-19/papers/lodders09.pdf#page=14)
