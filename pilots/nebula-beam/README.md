# Could a two-color beam light Hanny’s Voorwerp?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

Hanny’s Voorwerp is a cloud of glowing gas near the galaxy IC 2497. There is a well-studied natural explanation. We can still see the gas responding to radiation from a formerly brighter galactic nucleus. That makes it a useful place to ask how convincingly a glowing cloud could test a different idea.

Suppose someone wanted to make a distant cloud shine as a large, visible marker. A directed beam could deliver most of its photons just above the energy needed to ionize hydrogen, with a smaller component to ionize helium. We tested a source supplying **at most ten 100 eV photons for every hundred 15 eV photons**. We call these hard and soft photons, respectively.

**The proposed steady beam falls short in the reference model.** If 80 of every 100 soft photons ionize hydrogen, the measured spectrum requires at least **16.6 hard photons** per 100 soft ones. Even that assumes every hard photon ionizes singly ionized helium. The result weakens if much of the soft light misses the gas or the helium emission still reflects an earlier source. There is no evidence of an artificial beam.

![The reference model requires 16.6 hard photons per hundred soft photons at 80% efficiency. In a changing source model the measured ratio can persist for about 2,100 years after a change.](beam.svg)

[Published emission lines, Table 2](https://arxiv.org/pdf/0906.5304v1#page=8) · [Bounds](bounds.csv) · [Code](budget.py) · [Methods and sources](METHODS.md)

## Why counting photons matters

A 15 eV photon can ionize hydrogen. Removing the second electron from helium takes 54.4 eV. More soft light can make the energy budget look generous without supplying the photons helium needs.

The measured helium line at 4686 Å carries **0.40 ± 0.02** times the energy of the hydrogen Hβ line. Using the expected line emission per recombination, we get the following comparison for the same patch of gas.

| Test per 100 net hydrogen recombinations | Inferred requirement | Best available from the beam at 80% soft efficiency |
| --- | ---: | ---: |
| Energy in a partial accounting | At least 1,863 eV | Up to 3,125 eV |
| Net recombinations of doubly ionized helium | 20.76 | At most 12.50 |

The first test leaves room for the beam. The second rules it out under the stated conditions. The photon ratio uses the same aperture for both lines, so the distance to the cloud and the beam opening angle cancel.

Four parts of the same slit give requirements of **14.1 to 19.1** hard photons per 100 soft photons. They share the same observations. They cannot establish independent confirmation.

[Energy comparison](energy.csv) · [Four regions](zones.csv) · [Independent optimization](optimization.csv)

## What changes the answer?

- **Soft light escapes.** For the proposed mixture to work at the measured ratio, at most 48.2% of the soft photons can produce hydrogen ionizations if all the hard photons reach helium.
- **Another source helps.** At 80% soft efficiency, at least 39.8% of the observed helium line would need a different origin, even crediting all the hydrogen to the beam.
- **The gas remembers its past.** In an illustrative cloud with ten electrons per cubic centimetre and constant Hβ emission, a helium-to-hydrogen line ratio that begins at 0.60 falls through 0.40 about 2,109 years after switching to the tested source. This example does not date the actual event.
- **The conversion from light to recombinations matters.** With the reference atomic tables, the one-sided 95% lower requirement is 15.25 hard photons per 100 soft ones. Combining the paper’s alternative hydrogen yield with a cooler helium region lowers it to 9.95. That stress case cannot exclude ten.

[Assumption tests](stress.csv) · [Time-dependent model](echo.csv) · [Simulation results](power.csv)

## How often could the test be wrong?

With the reference atomic conversion and the quoted line scatter treated as Gaussian, the test falsely rejected a beam at the ten-photon boundary in **10,085 of 200,000 trials (5.04%)**. An unmodeled 10% relative calibration scatter raised this to **14.65%**. At 12 hard photons per 100 soft ones, the reference test distinguished that case from the ten-photon limit in **77.87%** of trials. The calculation tests a particular photon budget. It cannot estimate the probability of technology.

A stronger independent test would use a different cloud, measure hydrogen and helium in matched apertures, constrain how many low-energy photons escape, and model how the gas responds to changes in the source. The other clouds remain unused.

## Reproduction

From this folder in a clean Python 3.12 environment, run the commands below. Tested on Linux with Python 3.12.16. The scripts download a versioned paper and four pinned atomic data files, under 6 MB combined. They verify every input digest before use. Different platforms may change the last few digits.

```bash
set -eu
sha256sum -c MANIFEST.sha256
sha256sum -c plan.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in budget check echo figure
do
    python3 -B "../$step.py"
done
for output in ../*.csv ../beam.svg
do
    cmp "$output" "$(basename "$output")"
done
```

A second download reproduced the seven tables and graphic byte for byte. [Inputs](inputs.py) · [Checks](check.py) · [Local design](plan.md) · [Dependencies](requirements.txt) · [Checksums](MANIFEST.sha256)

GPT-6 developed the test, extracted the published measurements, wrote and ran the code, checked the calculations and drafted this report for @moussan. This independent exploratory study has no SETI Commons assignment, contribution ID or peer review.
