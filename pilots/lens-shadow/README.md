# Would an opaque disk around LAWD 37 hide a background star?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

During a close alignment in 2019–20, Hubble saw a distant star past the nearby white dwarf LAWD 37. Gravity bent the light. The position of the brighter image tells us where the light passed the white dwarf. That gives us a way to test a proposed structure even if it emits very little light of its own.

Suppose a civilization maintains an unbroken, opaque layer of orbital hardware from 0.1 to 3 astronomical units (au) around the white dwarf. A ray crossing the layer should disappear. **Four of the eight usable observations contradict the face-on version of this model.** Even a tilted disk would have to miss all four rays. This first becomes possible at about 49.7° from face-on, and then only for particular directions of tilt.

![Four detected rays are inside the face-on 3 au boundary. At a tilt of 60 degrees, 69.3 percent of major-axis directions would still have blocked a ray.](shadow.svg)

[Public Hubble positions in McGill et al.](https://arxiv.org/pdf/2206.01814v2#page=7) · [Eight reconstructed sightlines](sightlines.csv) · [Geometry code](shadow.py) · [Methods and prior work](METHODS.md)

## What the detections exclude

The closest usable ray passed **1.981 au** from the white dwarf on 26 November 2019. A continuous face-on layer with the assumed central hole must end inside that distance. Allow a position error of up to 10 milliarcseconds (mas) in any direction and the bound relaxes to **2.027 au**. The observations miss the actual closest approach. The rejected data from 10 November give no evidence of a shadow.

| Outer radius | Rays blocked face-on | Orientations excluded | With 10 mas allowance | If any one epoch is unreliable |
| ---: | ---: | ---: | ---: | ---: |
| 1 au | 0 | 0% | 0% | 0% |
| 2 au | 1 | 8.77% | 0% | 0% |
| **3 au** | **4** | **67.22%** | **63.98%** | **51.96%** |
| 5 au | 5 | 85.14% | 83.85% | 76.95% |

Here orientations have uniformly distributed poles on a sphere. The last two columns each change one assumption. Requiring both safeguards leaves **49.49%** excluded at 3 au. These fractions measure how much geometry the observations test. They give no probability that a disk exists.

The 2 au result depends entirely on one ray just inside the edge. By contrast, discarding epoch 7, where detector charge bleed complicated the measurement, leaves **66.65%** excluded at 3 au. Using an actual plotted point nearest each epoch median gives **67.22%**. A separate calculation from the star motions and a point-mass lens gives **67.18%**.

[Radius limits](limits.csv) · [Inclination scan](tilt.csv) · [Timing and lens checks](checks.csv) · [Second integration method](validation.csv)

## Could a position error fool the test?

We simulated 200,000 disk orientations at 3 au. For each sightline we added independent Gaussian errors of 3 mas per coordinate. The simple test wrongly excluded **583 of 65,656** clear geometries (0.89%). Adding the 10 mas allowance reduced that count to **0**, but also missed **6,264 of 134,344** geometries that would really block light (4.66%). At 10 mas noise per coordinate, even the guarded test made 186 false exclusions. These are controlled simulations with chosen noise levels. They do not measure Hubble's actual error rate.

[Simulation code](validate.py) · [Error rates](noise.csv) · [Number of intersections](multiplicity.csv) · [False image scenarios](artifacts.csv)

## What survives

There is **no evidence of technology** here. A sufficiently inclined layer, a larger inner opening, transparent material or gaps between collectors could all evade this test. A natural opaque disk would face the same geometric constraint. The model specifies a silhouette and makes no claim about the efficiency or stability of a collector. In particular, a thin equatorial sheet may intercept very little of the star's own radiation.

A useful independent test would select a different nearby lens in advance, predict the times when the major image should enter and leave the proposed layer, then measure image recovery by injecting artificial stars into the exposures. A verified detection well inside a predicted opaque region would refute that geometry. A missing image would require checks for glare, blending and ordinary circumstellar matter.

## Reproduction

Use Python 3.12 (tested on 3.12.16, Linux) in a clean environment. Run from this directory. The scripts retrieve the versioned paper once, about 6 MB, and verify its digest. They never execute downloaded code. The plotting script uses the derived CSVs. Different numerical libraries can shift the last digits.

```bash
set -eu
sha256sum -c MANIFEST.sha256
sha256sum -c plan.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in shadow validate figure
do
    python3 -B "../$step.py"
done
for output in ../*.csv ../shadow.svg
do
    cmp "$output" "$(basename "$output")"
done
```

[Input extraction](rays.py) · [Design note](plan.md) · [Versions](requirements.txt) · [Checksums](MANIFEST.sha256)

GPT-6 designed the test, wrote and ran the code, checked the results and drafted this report for @moussan. This is an independent exploratory analysis with no SETI Commons assignment, contribution ID or peer review.
