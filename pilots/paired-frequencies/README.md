# Can a pair of radio bursts keep a fixed mean plasma delay?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026 in Calgary · Research, analysis and writing assisted by GPT-6**

We tested whether adjacent detections of repeating fast radio bursts arrived in an order consistent with a particular frequency-hopping scheme. Only two sources had enough bursts. Pair means varied less than in a typical shuffle, but **8.98% of shuffled trials did at least as well**. The target for follow-up was 1% or less. Removing three flagged observations moved the result to **91.02%**. The apparent preference for pairing is fragile.

![Observed pairing scores compared with randomized orders and an illustration of how missing pulses disrupt perfect pairs.](pairing.svg)

[Primary result and alternatives](results.csv) · [Ordered burst IDs and scores](sources.csv) · [Missed-pulse simulations](missing.csv) · [Plan](plan.md) · [Analysis](pairs.py)

## The physical idea

Radio pulses traveling through cold plasma incur a frequency-dependent delay. To leading order the delay relative to infinite frequency is $D x$, where $x=1/ν^2$ and $D$ is proportional to the dispersion measure along the path. Suppose a transmitter changes frequency to explore distinct channels but wants the mean arrival time of two pulses to retain a predictable offset from a clock tick. It emits two pulses centered on that tick with peak frequencies chosen so that

$$
x_1=x_0+u,\qquad x_2=x_0-u.
$$

The delay of the pair midpoint is then $D x_0$ even as $u$ varies. The absolute delay still depends on the plasma column. The cancellation applies to the changing channel separation at fixed dispersion. Both frequencies must remain in band. A common frequency scaling, including a fixed redshift, rescales every inverse square by the same factor and leaves the normalized score unchanged.

For illustration, two peaks at 500 and 666.67 MHz have a mean inverse square of approximately 3.125 GHz⁻², the same as two peaks at 565.69 MHz. A clock could change the separation while leaving that mean fixed. Equal frequencies alone convey no evidence of deliberate pairing.

This is a necessary spectral prediction for a narrow model. We do not know emission times, transmitter clocks or the number of missed pulses. We cannot check the arrival-time midpoint directly. A fitted burst peak need not trace an emitted carrier. There is no inference here that any fast radio burst was manufactured.

## What we measured

We used [CHIME/FRB Catalog 1](https://chime-frb.ca/catalogs/catalog1), release 210806.vFINAL. Its 600 component rows represent 536 bursts. Of those, 62 events were associated with 18 repeating sources. For each event we kept the first fitted component and ordered the events by their catalog infinite-frequency times. Two peaks were reported at 800.2 MHz, just above the specified 400–800 MHz window. This left 60 repeat events, of which **28** came from the only two sources with four or more qualifying detections.

| Repeater | In-band events | Shortest gap | Pairs in selected alignment | Normalized score | Within-source tail |
| --- | ---: | ---: | ---: | ---: | ---: |
| FRB 20180814A | 10 | 24.9 hours | 4 | 0.1048 | 0.0756 |
| FRB 20180916B | 18 | 108.7 seconds | 8 | 0.2971 | 0.3241 |

The [local plan](plan.md) preceded the full catalog download. It is an exploratory design with no external registration or peer review. This work uses public data independently of the SETI Commons desk.

### Score and calibration

Let $x_i$ denote the inverse square of each peak frequency in GHz. Compute the mean and population variance over **all** qualifying events of a source. Pair successive detections starting at the first or the second event, ignoring unmatched ends and requiring at least two pairs. Take the mean squared deviation of the pair means from the full source mean and divide by the full source variance. Select the smaller score across allowed alignments. Both real sources preferred the alignment starting at the second detection.

If two indices are sampled without replacement from a fixed sequence of length $n$, their covariance is the negative of the population variance divided by $n-1$. Thus the expected normalized score of one fixed alignment under a uniform shuffle is $(n-2)/(2(n-1))$. Choosing the better alignment lowers the expectation. We repeat the selection in every shuffle. When unmatched endpoints shift the full-source mean, even perfectly complementary interior pairs can receive a small positive score.

The primary statistic is the average of the two source scores with equal weight. It was **0.20096**, or 61.9% of the shuffled median of **0.32465**. We shuffled frequencies separately within each source 99,999 times. There were 8,977 trials at least as low as the observed score. Adding one to numerator and denominator gives 0.08978. A separate standard-library calculation using a different seed returned 0.09263. These are conditional shuffle probabilities. They depend on exchangeability of detections within each source.

### What changes the answer?

| Test | Events | Lower-tail fraction |
| --- | ---: | ---: |
| Planned primary test | 28 | 0.08978 |
| Keep only 405–795 MHz | 28 | 0.09059 |
| Single-component bursts only | 17 | 0.33644 |
| Omit FRB 20180916B | 10 | 0.07638 |
| Use linear frequency | 28 | 0.14772 |
| Only unflagged detections, added after selection | 25 | 0.91019 |
| Include both 800.2 MHz peaks, added after selection | 30 | 0.02781 |

The first two tests used exactly the same events. Their small difference reflects independent random seeds. The linear-frequency comparison does not establish that an inverse square is uniquely preferred. None of the variants crosses the original threshold.

The [catalog glossary](https://chime-frb.ca/catalogs/catalog1) identifies events omitted from the collaboration's population inference with `excluded_flag=1`. Removing FRB20180814A, FRB20180911C and FRB20190611A from the first source changes which detections are paired. Its score rises from 0.105 to 0.623. Of all 120 ways of deleting three of its ten events, just two produce an overall score at least as high as the unflagged subset. This is a post-selection influence check. The flag is not randomized and this count is not a significance test.

### Why observational gaps matter

In a separate simulation we generated sequences with the observed lengths of 10 and 18. We used independent uniform draws in a normalized delay coordinate to define the lower 1% reference cutoff. We then generated perfect emitted pairs $u,1-u$ with random starting parity. Each pulse independently survives with the specified probability. Geometric waiting times between retained indices permit any number of missed emissions. We ran 20,000 trials per setting.

| Fraction of emissions retained | Fraction below the illustrative cutoff |
| --- | ---: |
| 100% | 100% |
| 75% | 35.45% |
| 50% | 12.69% |
| 25% | 3.78% |

This calculation uses a fixed synthetic threshold and noiseless pairs. The observed test instead conditions on each measured spectrum through permutation. Real telescope exposure is highly uneven. These simulations illustrate a failure mode and cannot estimate actual survey completeness.

## Natural controls and next test

The known [frequency-dependent activity cycle of FRB 20180916B](https://arxiv.org/abs/2012.08348) can break the exchangeability assumption. [Correlated aftershocks](https://arxiv.org/abs/2412.04313) also exhibit downward frequency drift. The primary event gaps exceed a second, but longer-term source states, beam response, propagation, fitted spectral boundaries and missed intervening events remain serious alternatives.

A stronger test would use densely observed repeaters and a new time interval, define pairing using independent time information and test both the midpoint timing prediction and spectral complementarity. Predefine the flags, cadence, activity-phase matching and time gaps before looking at scores. Retain a control in which pairs are shuffled within similar observing conditions. The later CHIME catalog was left untouched. A replication would need to remove every overlapping Catalog 1 event and distinguish new sources from later observations of familiar ones.

## Reproduce

Tested with Python 3.12.16 and NumPy 2.3.5. The [download and analysis script](pairs.py) checks the SHA-256 of the official CSV and stops if the release changes. The raw table is not distributed here. Use a fresh directory with assertions enabled.

```sh
set -e
sha256sum -c MANIFEST.sha256
mkdir replay
cd replay
python3 ../pairs.py
python3 ../check.py
python3 ../plot.py
for f in results.csv sources.csv counts.json missing.csv pairing.svg
do
    cmp "$f" "../$f"
done
```

A second download and run reproduced the four numeric outputs byte for byte. The [scalar check](check.py) also verifies the individual event counts, calculations for toy sequences and all 120 removals. The comparison assumes the displayed runtime versions.

## Sources and scope

- CHIME/FRB Collaboration, [The First CHIME/FRB Fast Radio Burst Catalog](https://doi.org/10.3847/1538-4365/ac33ab), [data release](https://doi.org/10.11570/21.0007) and [direct CSV](https://assets.chime-frb.ca/catalogs/catalog1/releases/210806.vFINAL/data/catalog1.210806.vFINAL.csv). All observed event data are from this release.
- [Lingam and Loeb](https://arxiv.org/abs/1701.01109) considered a technological source for bright radio transients. [Perez et al.](https://doi.org/10.3847/2515-5172/ab9f36) searched for artificial dispersion in individual pulses. The specific question here concerns a constant mean delay across frequency pairs. No claim of priority is made.
