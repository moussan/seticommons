# Kepler Q5 external profile check • supplement v3.0

## Findings

The detector recovered most known longer transits. **The catalog-scaled model overpredicted the short, deep controls.** All estimates below average per-star fractions equally, so stars with more transits do not dominate. Intervals are paired 95% percentile bootstrap ranges over stars, with 20,000 draws. Differences are observed minus model, in percentage points.

| Published planet stratum | Stars | Eligible pairs | Observed | Catalog-scaled | Physical disk | Difference and interval |
|---|---:|---:|---:|---:|---:|---:|
| All | 13 | 186 | 90.37% | 92.79% | 92.14% | −2.42 [−8.57, +2.94] |
| Short, near 1% | 0 | 0 | — | — | — | No original primary controls |
| Short, deep | 5 | 94 | 82.40% | 92.57% | 90.86% | −10.17 [−20.83, −1.00] |
| Long, near 1% | 7 | 76 | 94.69% | 91.93% | 91.93% | +2.76 [−2.78, +7.69] |
| Long, deep | 1 | 16 | 100% | 100% | 100% | Descriptive only |
| Long, all depths | 8 | 92 | 95.35% | 92.93% | 92.93% | +2.42 [−2.43, +6.80] |

The paired counts are 164 real hits, 169 template hits, 167 physical disk hits and zero negative hits. Fifteen pairs recovered only the real event and 20 only the scaled injection. All 22 real misses had fewer than four samples below the 0.5% threshold in every eligible core. The strongest short mismatch, KOI-195.01, gave 14/24 observed versus 21/24 injected. Dropping each short system in turn leaves the equal-star difference between −12.71 and −5.42 points. Only three of the five short systems showed a nonzero discrepancy, all negative. With just three independent non-ties a two-sided sign test would give 0.25. The small, clustered sample and multiple strata rule out a precise general bias claim.

The scheduled comparison covers 251 pairs, including 65 failing joint eligibility. It gives 75.46% observed and 74.97% injected per star, a difference of +0.50 [−8.19, +8.52] points. Each side scores its own unavailable windows as misses. On 249 real centers and 244 shifted centers with a nearby raw timestamp, 23 and 20 respectively had nonzero nearest-cadence flags. Of these, 11 and nine were flagged on all 12 other primary targets at that spacecraft cadence number. The 13 systems occupy 13 distinct channels. The unflagged near-center counts are based on any usable point within 0.02 d, so a flagged nearest sample need not disqualify an event. Shared spacecraft effects and event-dependent flagging remain possible. No off-phase detection occurred in any primary star. Under an illustrative independent exchangeable star model, zero of 13 stars with any such hit still allows a one-sided 95% upper of 20.6% per star over this window design. The paired windows do not give 186 independent false-alarm trials.

## What was selected

The frozen selector intersected 54 Holczer timing rows with 96 Rowe candidate models and used 55 period-filtered Santerne classifications and four additional published identifications. It excluded all 333 earlier candidate/control IDs and C-00364 science residues. The resulting 39 systems comprise 13 published planets and 26 exploratory candidates. Only the former enter the primary comparison. Sources, query URLs and per-system parameters are archived. These catalog fits use Kepler data including the Q5 era, so targets are external to our previous samples but ephemerides are not independent predictions from a different instrument. They were selected for obvious repeated signals. The experiment is conditional on known catalog events.

All 13 primary stars passed, with CROWDSAP 0.9865–1 and periods 2.684–17.855 days. The three absent Q5 keys are KIC 5164255, 7017372 and 10555365. KIC 10272640 had 2,229 usable cadences and failed the 2,500 cut. These four are exploratory. No substitutions occurred. All 35 retained stars have eligible pairs. Among the 22 retained exploratory systems, 292 eligible pairs yielded 74.65% observed versus 81.64% expected per star, with four shifted triggers all on KIC 7767559. The four short, near-depth exploratory stars had 33 pairs, 41.67% observed versus 50.83% expected and a difference interval [−40.0,+12.5] points. They do not fill the missing confirmed-planet stratum.

## Matching and interpretation

Use the original search.cpp unchanged. The detector requires a five-sample contiguous core, four deficits of at least 0.005 and three of at least 0.007 relative to the average of two side medians at offsets 32–52 cadences with at least 12 valid points each. Only finite positive SAP with zero quality and finite timestamps is usable. At each predicted center and the following half-period rounded to whole nominal cadences, require a valid timestamp within 0.02 d and an eligible core centered within ±0.06 d. Evaluate hits in that same ±0.06 d interval. The median absolute difference in nearest valid timestamp offsets was 5.62 s. Thirteen eligible pairs differed by over 90 s, so matching is approximate. No ephemeris adjustment was made.

For each shifted window inject on the actual SAP samples before recomputing local medians. At offset t from injected center, separation squared is `b² + [(1+k)²−b²](2t/T14)²`, for impact b and radius ratio k. Average the exact uniform-disk overlap at nine midpoint times in each 0.02043365-day cadence. Multiply by CROWDSAP and, for the primary template, the catalog-depth/central-overlap ratio. The alternate uses the unscaled overlap. A new qualifying center is a recovery. Existing negative triggers are counted separately. The straight chord is a shape approximation. Transit timing variations, grazing shapes, stellar limb darkening, catalog-depth conventions, unresolved companions, secondary eclipses, baseline changes and correlated flags can all matter.

Short means under three hours. Near means 7,500–14,999 ppm, deep 15,000–40,000 ppm. Bootstrap intervals use a fixed random stream and the original star as the resampling unit. Identical subsets in separate rows can have small Monte Carlo differences. There is no validated short near-depth or strongly diluted domain here. With zero primary short near-depth stars, compatible population recovery in that stratum spans zero to one without additional assumptions. This exercise cannot validate the random-phase search efficiency of an intermittent 20-day population, its occurrence, or its geometry. No inferred v2 rate was recalibrated from these controls.

## Separately frozen follow-up for short, near-depth transits

After the first 39 systems had been analyzed, a delayed NASA metadata response yielded three additional disjoint confirmed systems meeting the uncovered stratum. ADDENDUM.md froze them before obtaining their fluxes. The original targets, calculations and classifications were retained. All three new files passed the same Q5 requirements. This subgroup was selected in response to a gap and is separate from the original 13.

| Planet | Eligible | Real | Scaled | Unscaled | Shifted |
|---|---:|---:|---:|---:|---:|
| Kepler-695 b | 18 | 0 | 0 | 0 | 0 |
| Kepler-718 b | 35 | 23 | 31 | 29 | 0 |
| Kepler-43 b | 26 | 17 | 23 | 1 | 0 |

Across 79 eligible pairs, equal-star recovery was **43.70% observed versus 59.01% catalog-scaled and 28.90% unscaled**. The scaled difference was −15.31 points (star-bootstrap interval −23.08 to 0). The 105 scheduled comparisons gave 40.00% versus 52.22% scaled. All 18 eligible misses on Kepler-695 b failed the four-low-point criterion. For Kepler-43 b, the unscaled area ratio of 0.006704 is below the detector's median threshold even though the catalog reports a deeper center. A disk area and an observed central depth are different observables. For Kepler-718 b all 35 shifted windows could have a true transit in at least one baseline sideband, affecting up to six valid samples per side. No other addendum target showed this overlap. Thus an off-phase comparison can retain real-event contamination even without any shifted hits. The sample is too small to infer a transferable correction factor.

The same limited NASA reply retrospectively identifies KOIs 760.01, 813.01 and 850.01 from the original exploratory subset as Kepler-1976 b, Kepler-688 b and Kepler-702 b. No primary row was relabeled. Absence of KOI-728 from this bounded query supplies no disposition. Parameter differences across catalogs can move stars across a threshold. Results follow each frozen catalog and do not pool across definitions.
