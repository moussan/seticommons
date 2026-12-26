# How much oxygen could a CO₂ splitter supply at Gale Crater?

**Moussa El Najmi · independent SETI methods study · 26 December 2026**  
GPT-6 assisted with the hypothesis, literature review, plot extraction, programming, verification and writing. This exploratory analysis has no SETI Commons submission ID or independent scientific review.

**The early Curiosity measurements constrain a large source more strongly than a seasonal one.** A device that splits CO₂ and vents both products would make two CO molecules for each O₂ molecule. If both products survive equally, the CO in ten early experiments could account for at most **18.8%** of the sampled oxygen at the central readings, even assigning every CO molecule to the device. This is a ceiling. There is no evidence here that any of the oxygen came from technology.

The uncertainty in that ceiling matters. Using the individual plotted bars gives a conditional one-sided 95% upper limit of **39.0%** with arbitrary error dependence. Using larger typical measurement errors and allowing all sessions to share the same systematic error removes the exclusion of a half share. The scientifically useful outcome is a calibration requirement for a future test.

![The upper limit based on individual bars stays below half. The alternative using typical error floors crosses half at an assumed correlation ceiling of 0.358.](sensitivity.svg)

## What was tested

Could a vented CO₂ splitter account for **at least half of the O₂ in the air sampled**, taking the ratio of sums over equally weighted experiments? This question differs from whether it could account for a change between seasons. A device retaining its exhaust, an oxygen source based on water, or a system that selectively destroys CO would have a different signature. The test has no spatial extrapolation and estimates neither a production rate nor a global atmospheric fraction.

The reaction is demonstrated technology. [NASA describes MOXIE’s CO exhaust](https://www.nasa.gov/news-release/nasas-perseverance-mars-rover-extracts-first-oxygen-from-red-planet/). These Curiosity observations predate that demonstration. [Trainer et al. (2019)](https://doi.org/10.1029/2019JE006175) already reported seasonal composition changes, discussed atmospheric chemistry and used argon to track dilution. [Schwieterman et al. (2016)](https://arxiv.org/abs/1602.05584) explain why CO can accompany natural CO₂ photolysis. No match to the particular pooled bound and seasonal consistency test was identified in a targeted search. We make no priority claim.

## Results

| Question | Result |
| --- | --- |
| What did the instrument report? | The recovered mean volume mixing ratios are about 1,540 ppm O₂ and 579 ppm CO. A half share with equal retention and matched weights requires at least 1,540 ppm CO at that O₂ value. |
| Does one observation drive the bound? | Dropping one experiment at a time gives 37.1–41.3% upper limits with the plotted error model. Including the flagged sol 830 gives 38.8%. |
| What if CO disappears faster? | At 75% relative retention the upper limit reaches 52.0%. A half share survives. The equal-weight threshold is 78.02% relative retention. |
| What if measurement weights differ? | The exclusion disappears when the largest oxygen-to-CO weight ratio reaches 1.282. The actual weights need checking. |
| Does the signal identify a seasonal source? | No. Within two plotted error widths plus allowances, one example uses no splitter and another supplies 11.7% of pooled oxygen. These are examples of compatible models, not estimates of a real source. |
| What calibration would settle the half-share test? | Given matched weights and equal retention, a defensible standard deviation below **217 ppm** for the mean O₂ minus CO contrast would suffice at the present central values, after the specified reading allowances and with no further bias. |

### The calibration decision

The paper gives experiment-level error bars and larger typical O₂ errors in Table 3. We do not know which scale best captures absolute, repeated-session uncertainty. The second scenario takes the larger of each enlarged bar or the paper’s typical error for each gas. Both use a one-sided inequality that allows non-Gaussian errors. The correlation cap applies to different sessions within a gas. Cross-gas covariance remains unrestricted.

| Within-gas correlation cap | Plotted bars | Typical errors as minimums |
| ---: | ---: | ---: |
| 0 | 24.5% | 29.3% |
| 0.25 | 28.9% | 43.2% |
| 0.40 | 31.1% | 52.9% |
| 1 | 39.0% | No useful limit |

The second curve crosses half at **0.3575**. This is a sufficient condition on the error model, not a measured correlation or a necessary physical threshold. The simulation with a shared, oppositely signed Gaussian error and plotted scales rejected a true half share once in 200,000 trials. It rejected the half-share hypothesis in 89.6% of trials when the actual share was 20%. A skewed two-state error raised false exclusions to 4.87%. An additional unmodeled differential bias raised them to 6.13% in a separate stress test. These are simulations under stated assumptions.

## Data and validation

We extracted the plotted coordinates in [Figures 7b and 8 of the open article](https://api-digital.inta.es/api/core/bitstreams/d04d68b4-1001-4370-989f-4aac740c2c2d/content), linked the symbols to Table 1 by Mars year and solar longitude, and checked O₂/Ar against Figure 13a. The largest mismatch was 0.000407 in the dimensionless ratio. That checks the reading of a second plot of the same data. It cannot independently validate the instrument. Ten experiments from sols 45–754 form the main sample. The authors flag the onset of a CO problem at sol 830, which appears only in sensitivity checks.

The [table archive](https://doi.org/10.7910/DVN/CVUOWW/IRWCQS) was unavailable. Results are approximate and conditional on the plotted values. The source PDF is credited and linked, with no paper pages, copied plots or raw data tables redistributed. The derived chart is generated from our calculations. See [Methods and proof](METHODS.md) for the extraction, assumptions, checks and references.

The [original checkpoint](../mars-oxygen-checkpoint/) used rounded seasonal summaries. Here we use only individual MY31–32 observations. MY33–34 individual values and subsequent releases remain reserved. The earlier MY33 summary was already known. CO measurements needed for a matched MY33 test are absent from the usable series in this paper.

## Reproduce the analysis

From this folder with Python 3.12 and a fresh environment, run the following commands.

```sh
python -m pip install -r requirements.txt
python analyze.py
python check.py
python figure.py
```

Each script also accepts the same local PDF path as its first argument and verifies its SHA-256. The check script uses an independent linear program and direct covariance sums. The generators overwrite only this study’s calculated outputs. Floating-point results can vary slightly across platforms.

[Extraction audit](audit.csv) · [Source bounds](limits.csv) · [Calibration curves](correlation.csv) · [Gas retention and weights](retention.csv) · [Seasonal fits](seasonal.csv) · [Contrasting examples](examples.csv) · [Simulation trials](trials.csv)

**Next test.** Reconcile against the archived table, recover the per-ingestion weights and quantify the covariance of the two gas calibrations before any formal submission. A simultaneous measurement of CO, O₂ and an inert tracer with a separate instrument would test the same prediction without reusing this calibration.
