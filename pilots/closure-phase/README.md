# Could a light source beside a star hide a transit?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

An opaque collector crosses the center of Alpha Centauri A, blocking 1% of its near-infrared light. A compact source just outside the visible disk puts exactly that light back in each of six wavelength channels. A photometer sees no dip. Can an interferometer tell that the light has moved?

**The full test is inconclusive.** Seven of 60 measurements disagree with the reference star itself under the assumed errors. All seven are closure phases on triangles where the predicted fringe contrast on at least one side is very weak. A discrepancy there could reflect calibration, the star or shortcomings of the model.

**A follow-up test disfavors this particular geometry.** With those weak-fringe regions set aside, the star passes. Moving 1% of its light to a source 1.5 stellar radii from the center fails in every direction, even with doubled error floors. Moving the replacement source to the center instead allows a fit. We chose the restricted measurement set after seeing the failure of the full test. This leaves an exploratory constraint to check with fresh data.

There is no evidence of an artificial source or a transit. The observation is a snapshot of a star used as a test case.

![Left, the best fit worsens as more light is replaced. Right, ordinary companions are often confused with a balanced transit at 0.3 percent contrast.](contrast.svg)

## What the telescopes measured

We used one 256-second observation on 28 May 2016 from the VLTI/PIONIER measurements of [Kervella, Bigot, Gallenne and Thévenin](https://arxiv.org/abs/1610.06185). Pairs of telescopes measure the contrast of interference fringes. Three telescopes together also measure a closure phase, which can reveal an asymmetric image. The four telescope triangles share baselines, so they carry overlapping information.

The table gives the largest absolute residual, divided by its assumed error, after choosing the most favorable direction for the replacement source. The common cutoff is **3.34**. Lower scores fit better.

| Measurements used | Star | 1% replacement | Passing angles out of 3,600 |
| --- | ---: | ---: | ---: |
| All 60 | 49.40 | 24.80 | 0 |
| 36 squared fringe contrasts alone | 2.60 | 2.79 | 92 |
| 11 closure phases away from minima | 2.11 | 7.63 | 0 |
| 36 contrasts plus those 11 phases | 2.60 | 7.63 | 0 |
| Same 47, doubled error floors | 1.60 | 5.17 | 0 |

The restricted test drops 13 phase values, including all seven discrepancies. It retains a triangle at a wavelength only if every side has predicted stellar fringe contrast above 2%. A bound on how quickly the signal changes with angle closes the gaps between sampled directions. For the 47 retained measurements, even the between-angle lower bound is **7.46**, or **5.05** with doubled floors. These scores depend on the adopted model and are not detection significances.

At **0.3%** replacement, 39 directions on the grid pass the restricted test. At **0.4%**, zero pass with nominal floors but 231 pass with doubled floors. There is no universal contrast threshold here.

[Reference checks](baseline.csv) · [All test cases](tests.csv) · [Direction scan](angles.csv) · [Contrast scan](contrast.csv) · [Stress tests](stress.csv)

## Can ordinary structure fool the test?

We injected simulated signals into the actual telescope geometry. A flag requires both a poor fit to the symmetric star and at least one acceptable angle for the paired shadow and light source. Each cell counts 4,096 trials with independent Gaussian errors and nominal floors.

| True input | Flags at 0.3% | Flags at 1% |
| --- | ---: | ---: |
| Paired shadow and source | 3,984 | 4,005 |
| Ordinary unresolved companion | 3,386 | 0 |
| Dark spot approximation | 1,610 | 0 |
| Symmetric star | 70 | 0 |

At 0.3%, a companion fooled this screen **82.7%** of the time. At 1%, the lack of false flags in these particular controls depends on the error assumptions. With doubled floors and correlated channels, 198 of 4,096 companion trials passed as the pair. The trial inputs span a few geometries and do not measure the false-alarm rate in a real stellar survey.

[Injection counts](injections.csv) · [Independent visibility calculation](validation.csv) · [Methods, credit and limitations](METHODS.md) · [Local design record](plan.md)

## Reproduce

Use Python 3.12 in a fresh environment. The [model](model.py) retrieves a pinned [118,080-byte public observation file](https://github.com/fabienbaron/OITOOLS.jl/blob/cea9c7f53b26f6c0588e468ef9057fd06995d4e8/demos/data/AlphaCenA.oifits) and checks its SHA-256 before use. Only the specified snapshot enters the analysis. From this study directory on Linux, use an empty output directory.

```sh
set -eu
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir reproduction
cd reproduction
for script in scan validate injections plot
do
    python3 -B "../$script.py"
done
for expected in ../*.csv ../contrast.svg
do
    cmp "$expected" "$(basename "$expected")"
done
```

A clean rerun with a second download reproduced all seven CSV files and the graphic byte for byte under Python 3.12.16. Other numerical libraries may change the final digits. [Dependencies](requirements.txt) · [Checksums](MANIFEST.sha256)

Based on observations made with ESO Telescopes at the La Silla Paranal Observatory under programme ID 097.D-0350. See the [source notes](METHODS.md) for the observing team's complete programme credits.

GPT-6 designed the test, selected the snapshot, wrote and ran the analysis, checked the outputs and drafted this report for @moussan. This independent pilot has no SETI Commons assignment, contribution ID or peer review.
