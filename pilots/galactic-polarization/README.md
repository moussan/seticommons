# Could a polarized radio transmitter hide behind Sagittarius A*?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026, Calgary**

ALMA saw only 0.168 to 0.189 janskys of net linearly polarized light in six measurements of the Galactic Centre. **A 0.50 Jy transmitter could still fit every measurement. A 1.50 Jy transmitter could not, if its received light remained fully linearly polarized.** Light from an ordinary source can cancel a transmitter's polarization while adding to its total intensity. The measurements are also compatible with no transmitter at all.

![At full linear polarization the flux ceilings are 1.287 Jy for central values and 1.458 Jy under stress. In the limiting window a 500 mJy contribution and a minus 331 mJy background yield 169 mJy of net polarized flux.](polarization.svg)

[Six ALMA measurements](measurements.csv) · [24 limits](limits.csv) · [A hidden 0.50 Jy example](decomposition.csv) · [Noise trials](mixtures.csv) · [Code](hidden.py)

## The proposed signal

A long-lived transmitter could broadcast a broadband reference with a stable polarization so receivers could align their antennas. A bright radio source is a convenient sky landmark but a difficult place to recognize such a signal. We tested a reference unresolved against Sagittarius A* with the same received flux density, linear polarization fraction and electric-vector position angle in three frequency windows on two days.

The test concerns averages over each window and observing session. A narrow line, short burst, changing signal or resolved source could evade it. The test fluxes are deliberately extreme. For scale, a source at an illustrative 8 kpc delivering 1.50 Jy continuously across a full 16 GHz would have an isotropic-equivalent power of about $1.84\times10^{26}$ W from $4\pi d^2 S_\nu\Delta\nu$. Directional transmission would change the energy cost. We did not measure the intervening frequencies.

## The measurement that sets the limit

On **7 April 2017 at 215.1 GHz**, ALMA measured 2,404.74 mJy of total intensity and 169.11 mJy of net linear polarization. A 1,500 mJy fully polarized component would require at least 1,330.89 mJy of opposing polarization from just 904.74 mJy of remaining intensity. This exceeds the physical maximum. At 500 mJy, an opposing 330.89 mJy is enough. It requires 17.37% linear polarization in the background. One common orientation works across all six windows.

| Maximum steady flux in Jy | Central inputs | Favourable stress test |
| --- | ---: | ---: |
| Fully linearly polarized carrier | 1.287 | 1.458 |
| 80% linear polarization retained | 1.430 | 1.620 |
| Fully linearly polarized carrier, background capped at 20% | 0.542 | 0.649 |
| 80% retained, background capped at 20% | 0.650 | 0.779 |

The first two rows allow the background to be as polarized as physics permits. The 20% cap in the other rows is a hypothetical sensitivity check. The 1.50 Jy exclusion fails under the combination of 80% polarization and favourable measurement shifts. No probability or confidence level attaches to those shifts.

**Angle changes and polarization loss have different consequences.** Giving every frequency or even every measurement its own angle leaves these ceilings unchanged. A single window sets them. A post-plan [rotation test](rotation.csv) also applied 17 prescribed rotation measures from −1 to +1 million rad/m² to the window centres. The central ceiling varied by less than 0.004 Jy.

By contrast, variability *within* a window can reduce the averaged linear fraction. At 1.50 Jy the physical exclusion requires more than **71.59%** retained polarization for central inputs and **94.42%** under stress. For a constant-amplitude carrier with Gaussian orientation jitter, the latter boundary corresponds to only **9.71°** RMS. The [loss calculation](losses.csv) uses $f=\exp(-2\sigma_\chi^2)$ for angles in radians. These are post-plan diagnostics.

## What the calculation assumes

For a carrier incoherent with the rest of the source, Stokes intensities add. Write the measured linear polarization vector as $\mathbf P=(Q,U)$, total intensity as $I$, carrier flux as $B$ and linear fraction as $f$. A position angle $\chi$ gives direction $\mathbf e=(\cos 2\chi,\sin 2\chi)$. The background may vary arbitrarily between measurements. We require

$$
0\le B\le I,\qquad \lVert\mathbf P-fB\mathbf e\rVert\le k(I-B)+r.
$$

Here $k$ is the allowed linear fraction of the background and $r$ is an optional polarization error radius. Stokes V is left unconstrained. Including a known circular component in the background could restrict the fit further. We assume calibrated, comparable I, Q and U values for the same unresolved component. Spatial filtering, polarized extended structure, gain bias or an inappropriate calibration model can invalidate that assumption.

The [angle solver](hidden.py) intersects the allowed arcs on the doubled-angle circle and bisects in flux. At zero carrier all the measured points satisfy both background caps. For each direction the feasible interval is convex and contains zero, so the search is monotone. The triangle inequality independently gives

$$
B\le\min_j\left\{I_j,\frac{kI_j+\lVert\mathbf P_j\rVert+r_j}{f+k}\right\}.
$$

The [second calculation](certificate.py) tries the direction of the limiting vector at this upper bound and checks every residual. It attains all 24 tabulated limits within $10^{-6}$ mJy of printed values. This need not happen in general. For two observations with total intensity 100 and opposite linear vectors of length 60, individual bounds allow 80 but a fixed direction allows only 32. The [geometry checks](test_geometry.py) also recover 1,000 known noise-free mixtures.

For the stress test, before applying a 1.10 scale to all Stokes quantities, we raise $I$ by $0.01I+2\delta I$ and allow $r=0.30\lVert\mathbf P\rVert+2\sqrt{\delta Q^2+\delta U^2}$. The deltas are published errors. Goddi et al. discuss an additional 10% Band 6 flux-scale uncertainty and sizable differences in extracted Q and U for this source. The disk is a chosen sensitivity model. It does not encompass every possible bias. The [inverse calculation](required.csv) gives the minimum background polarization needed at 0.50, 1.00 and 1.50 Jy.

## How often can this test mislead?

We ran [eight sets of 10,000 synthetic experiments](mixtures.py). Each uses the six measured total intensities and errors, independently random background directions, a 5% Gaussian gain scatter shared within each day, 0.5% extra intensity scatter and independent Q and U scatter of 10% of the true net polarized amplitude in quadrature with the quoted errors. For injections the true reference is along positive Q. The solver is free to choose any one common angle. The generated noise and background directions are illustrative.

| Experiment | Central decisions | Decisions under stress |
| --- | ---: | ---: |
| No carrier, 7% background, physical cap, 0.50 Jy allowed | 10,000 / 10,000 | 10,000 / 10,000 |
| Same null model, 1.50 Jy allowed | 0 / 10,000 | 236 / 10,000 |
| Real 1.50 Jy, 7% background, physical cap, wrongly excluded | 5 / 10,000 | 0 / 10,000 |
| Real 0.50 Jy, 20% background at the assumed cap, wrongly excluded | 9,357 / 10,000 | 5 / 10,000 |

The first row illustrates why compatibility cannot support a detection. The last row shows how brittle a tight background assumption becomes near its boundary. In another trial, with a real 0.50 Jy carrier and a 7% background, a naive rule requiring net polarization to exceed the carrier in every window falsely rejected 9,770 of 10,000 cases. The common-angle model with the 20% cap retained all 10,000. None of these experiments estimates the probability that a transmitter exists.

## Data, credit and next test

The [input file](measurements.csv) adapts six factual rows from [Goddi et al. 2021, Table 10, version 1](https://arxiv.org/html/2105.02272v1#A5.T10), [published paper](https://doi.org/10.3847/2041-8213/abee6a), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) as indicated on the [version record](https://arxiv.org/abs/2105.02272v1). We selected the 213.1, 215.1 and 229.1 GHz Sgr A* rows on 6 and 7 April, split reported uncertainties into separate columns and normalized dates. All fluxes and errors are in mJy. Table 5 identifies ALMA project ADS/JAO.ALMA#2016.1.01404.V. We excluded 227.1 GHz on both days because the authors flag absorption there. We used the published fluxes without reprocessing observatory data.

[Breakthrough Listen](https://arxiv.org/abs/2104.14148) and [a periodic signal search](https://doi.org/10.3847/1538-3881/acccf0) previously targeted the Galactic Centre. Goddi et al. already study natural polarization and component mixing. This pilot applies [ordinary Stokes additivity](https://www.pas.rochester.edu/~blackman/ast461/lectures_rad_proc_2023.pdf) to bound an additional constant reference under arbitrary background cancellation. No claim of priority is made.

The [local plan](plan.md) preceded numerical extraction. It is exploratory and was never independently preregistered. The **11 April Sgr A* measurements** remain outside the pilot. A follow-up could lock the 0.50 Jy example and its angle of −67.88° before testing that date with an independently justified background bound. That epoch shares campaign systematics. A new campaign would give a stronger check.

GPT-6 proposed the test, wrote and executed the software, verified results and drafted this note for @moussan. This independent study has no SETI Commons assignment or review and reports no detection.

## Reproduce

Only Python's standard library is needed. The reference run used Python 3.12.16. Run from this directory. The source step reads versioned public HTML and parses the selected measurements. All analysis scripts read the checked-in measurements, which are compared with the fresh extraction before use. Skip the two lines involving source extraction and comparison for an offline run.

```bash
set -e
sha256sum -c MANIFEST.sha256
mkdir reproduction
cd reproduction
python3 -B ../source.py
cmp measurements.csv ../measurements.csv
for step in hidden certificate test_geometry mixtures rotation figure
do
    python3 -B "../$step.py"
done
for output in limits.csv decomposition.csv required.csv mixtures.csv rotation.csv losses.csv polarization.svg
do
    cmp "$output" "../$output"
done
```

The [source extractor](source.py) is pinned to manuscript table identifiers. Seeds and counts are in [mixtures.csv](mixtures.csv). A clean run reproduced all seven CSV files and the figure byte for byte. Other Python or math-library versions may differ in final digits.
