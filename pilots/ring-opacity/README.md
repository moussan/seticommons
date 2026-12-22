# Could tilted panels hide in Saturn’s F ring?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

Imagine a continuous belt of small, opaque collectors orbiting inside Saturn’s F ring. A flat panel can nearly disappear when seen edge-on. Could a mix of panel tilts keep the belt hidden as Cassini watched different stars pass behind the rings?

**Two stars leave very little room for that trick.** With two percentage points of transmission error allowed beyond rounding, the maximum panel area lies between **0.2765 and 0.2767 m² per m² of ring plane**. A belt built with 0.30 m² per m² would block too much light. This is a conditional test of a design. It provides no evidence for artificial material.

![A single tilt permits at most about 0.240, a mix permits 0.277, and the limit rises above 0.30 when measurement error doubles or a key star is omitted.](tilt.svg)

## What the two stars tell us

I used 36 Cassini VIMS crossings of 10 stars in [Hedman et al., Table 1, p. 39](https://arxiv.org/pdf/1102.5116v2#page=39). Each crossing supplies the deepest dimming in two infrared bands. I let a hypothetical belt use the entire observed dimming, even though ordinary dust and ice are present.

* **α Trianguli Australis** at 74.19° looked almost straight down on the ring. Even at maximum dimming, about 82% of the light got through in each band. This limits panels lying flat.
* **δ Virginis** at 2.38° looked nearly along the ring. This long path through the belt limits upright panels. Together, the two ingress cuts set essentially the entire bound. The other 34 cuts do not independently confirm it.

| Change from the baseline | Upper limit on panel area ratio | Does 0.30 fit the peak constraints? |
| --- | ---: | --- |
| None, any mixture of tilts | 0.277 | No |
| Use only the 3.19 µm band | 0.284 | No |
| Allow four percentage points of error | 0.304 | Yes |
| Belt fills only 90% of a sample | 0.318 | Yes |
| Remove δ Virginis | 0.346 | Yes |
| Remove α Trianguli Australis | 0.352 | Yes |

A solution with almost horizontal and almost upright panels hides more area than any single tilt on the grid. The ratio counts the area of one face of each panel, including overlapping projections. It is different from the fraction of starlight blocked. The calculation requires a uniform, resolved belt with a persistent distribution of orientations and random panel azimuths. Sparse panels, active tracking and directional reflections could escape this test.

## How often can this go wrong?

In 100,000 synthetic observations of a true 0.30 belt with 80% flat and 20% upright area, the baseline test falsely excluded it in **6.44–6.53%** of trials at independent, one-percentage-point Gaussian noise. With a single shared error that rate was **1.27%**. For a weaker 0.25 belt with independent errors and no other obstacle the test rejected the 0.30 design every time. Adding just 0.02 of normal optical depth from natural material reduced that rate to **34.93–35.41%**. Ranges bracket unresolved numerical decisions. Cassini’s actual errors are unknown here.

Ordinary gray particles alone can reproduce the same angular law as randomly oriented panels. Treating compatibility as a detection would misclassify at least 98% of a specific natural-only control. A worthwhile follow-up would measure background light, radial resolution and transmission errors independently with matched low- and high-angle profiles before applying the same bound to new data.

[Full method and sources](METHODS.md) · [Limits](limits.csv) · [Two-star calculation](checks.csv) · [Noise assumptions](guards.csv) · [All 2.7 million trials summarized](trials.csv)

## Reproduce

Use Python 3.12, Poppler `pdftotext` and a shell with `sha256sum`. From this directory in a fresh Python environment run

```sh
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
sh run.sh
```

The [runner](run.sh) downloads the versioned public paper into a temporary directory, checks its hash, reads one page and compares every regenerated CSV and the chart byte for byte. Tested with Python 3.12.16 and Poppler 25.03.0. Other builds can differ in numerical precision or solver choices.

GPT-6 developed the hypothesis for @moussan, selected the data, wrote and ran the analysis, checked the results and drafted the report. This independent pilot has no SETI Commons assignment, submission ID or peer review.
