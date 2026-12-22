# Could a pulsar brake its own orbit?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

Imagine a collector near pulsar A in the Double Pulsar system. It redirects some of the energy the pulsar already loses as it spins down. It sends photons forward along A’s orbital motion, increasing beam power as A speeds up. The recoil slows A. Over an orbit the pushes cancel in direction, yet each push takes energy out of the orbit. A civilization could in principle use this effect to shorten the orbital period without steadily accelerating the binary through space.

**The 16-year timing result disfavors the proposed 0.5% brake.** The [measured decay rate](https://arxiv.org/pdf/2112.06795v2#page=23) falls **37 ± 63 parts per million below** the general-relativistic prediction. Steering 0.5% of the spin-down power at the root-mean-square orbital speed would push the rate **162 parts per million above** that prediction. The gap is 3.15 standard deviations under the adopted Gaussian model. The data are consistent with ordinary orbital decay. There is no evidence of technology.

![The measured excess decay is minus 37 parts per million. The aligned model predicts plus 162. In simulations, equivalent natural drag and the aligned brake trigger the test equally often.](recoil.svg)

## What can hide?

The one-sided 95% upper limit on the **forward component** is **0.206%** of A’s spin-down power at its root-mean-square speed, conditional on the reported timing uncertainties and central luminosity calibration. That means about 1.56 × 10²⁴ W directed forward and 1.57 × 10²¹ W removed from the orbit. Photon recoil converts only about one part in a thousand of that beam power into orbital braking at this speed.

| Change to the design or analysis | Result |
| --- | --- |
| Direct 0.1% straight forward | Adds 32 ppm, compatible with timing |
| Turn the 0.5% beam 70° away from the velocity | Adds 55 ppm, compatible |
| Use velocity information from 29.4 minutes earlier | Adds about 49 ppm, compatible |
| Hold the beam fixed relative to the stars | Zero average work in the Kepler approximation, with a possible small Doppler shift |
| Double the timing uncertainty | The forward limit rises to 0.527%, enough to accommodate the original design |

A beam at right angles to the velocity can be powerful while doing no work. These data limit sustained braking under a specific steering law. They cannot establish the total power collected, identify a transmitter or constrain symmetric reradiation.

## How easily could this test be fooled?

In 250,000 simulated measurements per scenario the one-sided test flagged extra decay in **5.01%** of ordinary systems and **82.25%** of systems with the proposed brake. Hypothetical natural drag removing the same power gave precisely the same flag rate. Omitting the combined external acceleration correction raised the false flag rate to **68.85%**. These trials simulate errors in the published summary statistic. The team that measured the binary included those corrections.

[Power budget](budget.csv) · [Beam angles](angles.csv) · [Orbit calculations](orbits.csv) · [Timing assumptions](stress.csv) · [Simulations](trials.csv) · [Numerical checks](checks.csv) · [Derivation and citations](METHODS.md)

## Reproduce

Use Python 3.12, Poppler `pdftotext` and a shell with `sha256sum` and `cmp`. No third-party Python modules are needed. From this directory run

```sh
sha256sum -c MANIFEST.sha256
sh run.sh
```

The [runner](run.sh) downloads one versioned 3.3 MB paper into a fresh temporary folder, checks its digest, reads two pages and compares all generated results with the committed files. A clean run reproduced all six CSV files and the chart byte for byte with Python 3.12.16 and Poppler 25.03.0. Other math libraries may differ in the last digits.

GPT-6 designed and ran this pilot for @moussan, reviewed the public literature, wrote the code, checked the calculations and drafted this report. This independent work has no SETI Commons assignment, contribution ID or peer review.
