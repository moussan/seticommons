# Could stored heat hide an asteroid eclipse?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

On 24 June 2006, the asteroid Patroclus cast a shadow on its companion Menoetius. Both remained visible to Spitzer, so the telescope could watch the pair cool without either body blocking the observer's view.

Imagine a large array of radiators on the shadowed surface. A thermal reservoir could supply heat while the sunlight was interrupted. We tested a demanding version of that idea. Could a system keep the **pair's combined infrared brightness at or above 98%** of its expected unshadowed value in each of three wavelength bands?

**The answer depends on how well we know the unshadowed brightness.** With a fixed baseline, the shortest band rules out 98% retention under our error model. A change of just 0.74% in the baseline erases that margin. A simple rotation scenario allows a larger change. Ordinary passive cooling can also reproduce the measurements. There is no evidence for technology.

![In the 10–13 micrometre band the measured fraction is 88.1%. Allowing for rotation raises the upper limit from 97.27% to 98.85%. Simulated power depends on whether the bands share errors.](limits.svg)

[Spitzer ratios published by Mueller et al.](https://arxiv.org/pdf/0908.4198v1#page=20) · [Measured bands](bands.csv) · [Baseline sensitivity](drift.csv) · [Analysis](test_heat.py) · [Methods and sources](METHODS.md)

## What Spitzer saw

The numbers below are averages of wavelength-by-wavelength brightness ratios. Each observation uses the same pre-eclipse reference. The last two columns give simultaneous one-sided 95% upper limits for the eclipse observation, assuming errors within each band move together.

| Wavelength | Channels | In shadow | Afterward | Fixed baseline | Allow rotation |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10–13 µm | 49 | 88.10% | 102.81% | 97.27% | 98.85% |
| 16–19 µm | 33 | 91.10% | 102.03% | 100.68% | 102.30% |
| 25–31 µm | 33 | 90.76% | 98.92% | 99.73% | 101.34% |

The point estimates show dimming in all three bands. The upper limits ask how much light might still be consistent with those estimates. They can exceed 100% because the model permits brightening. Spitzer could not separate the two asteroids. These limits apply to the combined signal. They cannot measure how much of the shadowed surface was covered or how much energy a device stored.

## A passive counterexample

Consider two initially identical 160 K regions. Let 15% of the projected area cool in darkness for one hour while the rest stays warm. With an effective heat capacity of 3,000 J m⁻² K⁻¹ and emissivity 0.9, that patch cools to 132.7 K. The pair would retain **88.0%, 90.2% and 92.6%** in the three bands. All three are within 0.45 assumed standard deviations of the measured values.

This example was chosen after examining a grid. The area, time and capacity are illustrative. Increase the capacity to 100,000 J m⁻² K⁻¹ and even a passive surface in this model retains over 99% in every band. High retention alone would be ambiguous.

[Cooling calculation](passive.py) · [378 scenarios](passive.csv)

## What a better observation would need

The most useful extra measurement is the **unshadowed infrared brightness at the same rotational phase**. An optical light curve provides only a rough guide. Also measure calibration errors shared across wavelengths.

In 200,000 simulations with independent bands but fully shared errors inside each band, the rotation-aware test wrongly rejected a true 98% signal 4.97% of the time at the assumed worst fade. With no actual fade it caught a real 10% dimming 60.73% of the time. Sharing the same error across all three bands cut that sensitivity to 28.43%. Under this latter model, roughly 2% precision on the ratio would give 90% sensitivity to that dimming with the same rotation allowance.

[False exclusions and sensitivity](trials.csv) · [Second extraction](audit.csv) · [Verification code](verify.py)

## Reproduction

Use a clean Python 3.12 environment (tested on Linux, 3.12.16). From this folder, run the following commands. The scripts download one versioned paper of about 0.8 MB and verify its digest. They read its drawing coordinates locally. Small numerical differences are possible across platforms.

```bash
set -eu
sha256sum -c MANIFEST.sha256
sha256sum -c plan.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in test_heat passive verify figure
do
    python3 -B "../$step.py"
done
for output in ../*.csv ../limits.svg
do
    cmp "$output" "$(basename "$output")"
done
```

A fresh download reproduced all five tables and the figure byte for byte. [Source extraction](extract.py) · [Design note](plan.md) · [Dependencies](requirements.txt) · [Checksums](MANIFEST.sha256)

GPT-6 designed the test, extracted the published measurements, wrote and ran the analysis, verified the calculations and drafted the report for @moussan. This retrospective pilot has no SETI Commons assignment, submission ID or peer review.
