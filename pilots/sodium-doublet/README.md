# Could a laser hide one sodium line during transit?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026, Calgary**

A planet crossing its star can leave two sodium absorption lines in the starlight. Imagine an emitter that tracks the planet's velocity and adds light only in the stronger line, D2. We used the neighboring D1 line as a control. A sufficiently strong emitter could make D2 **shallower than D1**.

**None of ten planets showed a significant reversal.** The measurements also test whether a specified amount of light could be hidden. Only **WASP-189 b** disfavored filling 75% of the original D2 depth in both reductions of the spectra. All ten still admit 50% filling under the conservative screen. No evidence for a laser emerged.

![Only WASP-189 b has both upper limits below 75%. In synthetic fits, narrowing a centered emission line to one tenth of the absorption width reduces the apparent filling from 75% to 14.6%.](comparison.svg)

[Source measurements, Table 6](https://arxiv.org/pdf/2205.01623v2#page=15) · [Individual limits](fits.csv) · [Both reductions](stable.csv) · [Profile tests](profiles.csv) · [Analysis](screen.py) · [Methods](METHODS.md) · [Reproduce](#reproduction)

## What would have to be true?

The numerical limits apply to light that fills the **same shape** as the absorption after instrumental broadening. Such a source might sweep its frequency across the line during each exposure. It would have to be visible during transit, avoid the comparison exposures and leave D1 alone.

Our simple model allows passive D2 absorption between one and two times the D1 depth. After filling fraction $f$, the surviving ratio is between $1-f$ and $2(1-f)$. A 75% fill therefore predicts that the remaining D2 depth is at most half the D1 depth. A 50% fill can leave equal depths, indistinguishable here from saturated gas.

The survey reports Gaussian line fits. These are imperfect proxies for the depths in that simple model. We used the weighted combination of spectra for the primary test, then required agreement from the unweighted analysis of the same observations. We allowed for the reported precision of the printed numbers and any correlation between the two line errors. We controlled the nominal family error budget at 5% across ten planets and both directions under the Gaussian assumptions in [Methods](METHODS.md).

## The strongest constraint is fragile

In the weighted analysis, WASP-76 b, WASP-121 b and WASP-189 b fail the 75% fill prediction. Only WASP-189 b also fails under the alternative reduction. Its baseline upper endpoints are 57.3% and 60.3%, respectively. The table reports the larger endpoint, which requires an exclusion to survive both reductions.

| WASP-189 b assumptions | Upper endpoint for D2 filling |
| --- | ---: |
| Baseline, unknown correlation and printed rounding | 60.3% |
| Treat printed numbers as exact inputs to the error model | 42.9% |
| Independent line errors with rounding | 49.8% |
| Allow a natural ratio up to 2.1 | 62.2% |
| Increase both standard errors by 25% | 67.7% |
| Allow 100 parts per million of residual bias per line | 67.4% |
| Allow 300 parts per million per line | 79.2% |

An adverse residual of about **229 parts per million per line**, with opposite signs, is enough to erase the 75% exclusion. This is a calculated tolerance. We did not measure such a residual. The survey discusses stellar rotation, variations in the stellar spectrum across the disk and possible interstellar contamination for this target. The tightest constraint deserves a fresh reduction of the individual exposures.

## A narrow line can escape this test

We added synthetic light at the center of a Gaussian absorption line and fitted the remaining signal with a single Gaussian. With the same line width, 75% injection produced 75% apparent filling. At one tenth of the absorption width it produced only **14.6%**. The narrow signal left a large residual in the synthetic spectrum. A dedicated search in the original pixels might find something the reported Gaussian depth misses. This pilot gives no limit on arbitrary narrow lasers, either in peak power or emitted energy.

## What would a false alarm look like?

In 100,000 simulated ten-planet surveys with equal natural depths, zero added light and independent line errors, **11 surveys** produced at least one false reversal. With perfectly anticorrelated line errors that rose to **1,197 surveys**. Keeping that worst-case correlation and increasing actual errors by 50% without changing quoted errors yielded **17,836**. A spurious reversal would require follow-up even if it formally passed the threshold.

For a synthetic 75% fill and equal initial depths, the weighted screen recovered the reversal in 62.3% of WASP-76 b trials and only 4 of 100,000 WASP-189 b trials under independent errors. The strongest limit and the best search target differ. The former depends on how deep D2 actually is relative to D1. Finding a reversal requires a sufficiently well measured D1. These simulations use the reported D1 depths as design scales. They do not measure occurrence rates or success in real raw spectra.

[Survey simulations](families.csv) · [Target sensitivities](sensitivity.csv) · [Exact rounding check](analytic.csv) · [Residual tolerances](verification.csv) · [Passive gas controls](passive.csv)

## Reproduction

Start in this folder with Python 3.12.16, GNU checksum tools and Poppler's `pdftotext` (tested with 25.03.0). Use a fresh Python environment and leave assertions enabled. The code downloads the 1.5 MB versioned article into the replay folder and checks its digest. You can also place that exact PDF there as `survey.pdf` before running the loop.

```bash
set -eu
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in screen simulate profiles validate plot
do
    python3 -B "../$step.py"
done
for output in analytic.csv families.csv fits.csv passive.csv profiles.csv sensitivity.csv stable.csv verification.csv comparison.svg
do
    cmp "$output" "../$output"
done
```

A fresh download reproduced all eight result tables and the figure byte for byte. Last digits in nonlinear fits may vary by platform. The [local design](plan.md) followed inspection of the paper. This is retrospective. All raw spectra and new transits were left unused. Reprocessing the same nights would test the method. A separate observation would be needed for independent validation.

GPT-6 developed the hypothesis, wrote and ran the code, verified the results and drafted the report for @moussan. This independent study has no SETI Commons assignment, submission ID or peer review.
