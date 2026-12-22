# Could a collector tap a black hole during a merger?

**GW150914 · Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026, Calgary**

A collector that drains a newly formed black hole's rotation would change **both its mass and its spin**. Could a large drain hide inside the published measurements of the first gravitational-wave event? We compared what the early signal predicts under ordinary general relativity with what the fading signal, or ringdown, allows.

**No drain is needed.** The two regions overlap without any extraction. They also allow half of the predicted rotational reservoir to disappear. A drain of 90% fails the joint mass and spin test in the primary model, even after enlarging both regions by 10%. This is a consistency check on the published contours. It gives no evidence of technology and no statistical exclusion at a stated confidence level.

![The primary late ringdown allows at most 69.9% rotational depletion. The peak model allows 88.2% and crosses 90% with expanded regions.](limits.svg)

[Measurements, Fig. 4 and Table I](https://arxiv.org/pdf/2012.04486v2#page=3) · [Numerical limits](envelope.csv) · [Allowed examples](examples.csv) · [Code](energy.py) · [Methods](METHODS.md) · [Reproduce](#reproduction)

## What could fit?

We use the early part of the signal to predict the final black hole **if the merger proceeded normally**. That prediction is a counterfactual. We have no measurement of an already settled black hole before extraction. The primary comparison uses only the fundamental ringdown mode starting 3 milliseconds after the peak. The alternative starts at the peak and adds an overtone. Both use the same event.

| Ringdown fit | Maximum depletion of rotational energy | Maximum energy exported as a share of total predicted mass-energy | Maximum depletion with both regions enlarged 10% |
| --- | ---: | ---: | ---: |
| Late, primary | 69.9% | 4.25% | 74.7% |
| Peak, alternative | 88.2% | 4.98% | 92.0% |

These are approximate attainable values. We searched from zero to full export efficiency. The two maxima occur at different starting spins. For example, the late model allows a 69.9% drain of a relatively small reservoir, exporting about 3.29% of the total. The largest total export occurs at about 56.2% depletion of a larger reservoir. The 5% reference line is exploratory. Enlarging the contours takes the peak export maximum to 5.28% and the late maximum to 4.59%.

A concrete **half-drain** example starts with redshifted mass 69.8 solar masses and dimensionless spin 0.730. At full export efficiency the result is 66.92 and 0.556. Both endpoints lie inside the relevant regions. At **zero drain**, a mass of 70.6 and spin of 0.710 fit both. There is no basis here to prefer the half-drain example.

Two simplifications change the answer substantially.

- **Dropping the mass and spin pairing** raises the late ceiling to 89.5% and the peak ceiling to 96.4%. The [independent ranges](rectangles.csv) admit combinations the actual contours omit.
- **Allowing some energy to remain in the hole** lowers the late ceiling to 65.3% for 50% export efficiency. The rest of the drain increases the irreducible mass. [Five efficiencies and boundary checks](bounds.csv) show the dependence.

## How easily could noise mislead us?

We translated the measured shapes in a synthetic experiment with correlated mass and spin errors. The two regions sometimes failed to overlap even when we injected zero extraction. With the late model, 880 out of 20,000 such experiments gave this false alarm. Increasing the true error scale by a quarter raised that count to 2,218.

| Test in the late model | Zero drain | Half drain | 90% drain |
| --- | ---: | ---: | ---: |
| Disjoint regions, baseline errors | 4.40% | 49.25% | 99.98% |
| Disjoint regions, 25% larger errors | 11.09% | 53.27% | 99.76% |
| Directional score, baseline errors | 1.01% | 40.71% | 99.98% |

Each entry is the fraction flagged in that scenario. The directional score looks specifically for the predicted mass and spin shift and uses a nominal one-sided 1% threshold. The larger false-alarm rate for disjoint regions matters when comparing sensitivity. These are synthetic estimator experiments at a single starting point with full export. They cannot establish the real detector's false-alarm probability. [Overlap trials](overlap.csv) · [Directional trials](trials.csv) · [Noise scales](moments.csv)

## Where the interpretation breaks

A 3 ms delay gives very little time for any process to operate. The peak alternative gives no post-peak interval at all. A real intervention could disturb the waveform used to estimate the remnant. Our model requires that the early prediction stays valid and that the later signal still looks like an ordinary Kerr ringdown. It supplies neither an engineering mechanism nor proof of a physically possible transition on that timescale.

Even if a future measurement failed the zero-drain test, conventional energy loss, waveform errors, uncertain timing and detector noise would need investigation. A change in the black hole alone cannot tell us who, if anyone, captured the energy. The calculation addresses extraction from rotation and says nothing about intercepting waves already in flight.

We left **GW250114 and every other event unused**. Before testing another event, fix a start time and noise model, calibrate the statistic on waveform injections with the same inference procedure, and specify how natural alternatives will be tested.

## Reproduction

Run these commands from this folder in a fresh environment with Python 3.12.16, a POSIX shell and GNU checksum utilities. The first script downloads the hash-checked article into the replay directory. An existing copy there named `isi.pdf` also works if its digest matches. Use a fresh directory and leave assertions enabled.

```bash
set -eu
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in energy envelope check trials overlap figure
do
    python3 -B "../$step.py"
done
for output in bounds.csv envelope.csv examples.csv rectangles.csv moments.csv trials.csv overlap.csv limits.svg
do
    cmp "$output" "../$output"
done
```

A fresh download reproduced all seven CSVs and the original graphic byte for byte. Platform differences can affect last digits. The [local plan](plan.md) records which checks preceded the calculation. This was a retrospective pilot. [Methods and sources](METHODS.md) distinguish the planned checks from extensions.

GPT-6 developed this hypothesis, wrote and executed the analysis, checked the results and drafted the report for @moussan. This independent study has no SETI Commons assignment, submission ID or peer review.
