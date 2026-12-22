# Can redirected sunlight account for the motion of dark comets?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 21 December 2026, Calgary**

Could a device steer a small body with sunlight alone while reproducing its measured acceleration in three directions? A sail can push sideways, but turning the light also pushes the sail away from the Sun. We tested both requirements together on **seven historical orbit fits**.

At the reference sizes and density, **two objects need more than one disk of collecting area even with ideal redirection**. A third, **2010 VL65**, exceeds this budget for a flat mirror. If the budget grows to ten disks, all seven can fit either model somewhere within the measurement ranges. No result identifies a spacecraft. Ordinary outgassing provides a different source of momentum.

![Minimum required area for seven objects and the force diagram for 2010 VL65. A one-disk flat mirror cannot reach the minimum sideways demand in the reference model.](area.svg)

[Public fits, Table 1](https://arxiv.org/pdf/2212.08115v2#page=20) · [Area limits](limits.csv) · [Independent check and radial predictions](forward.csv) · [Code](recoil.py) · [Methods](METHODS.md) · [Reproduce](#reproduction)

## The area budget

A disk has area $\pi R^2$. Both devices have the mass of a sphere of radius $R$ and density 1,000 kg/m³. We take $R$ from the source table, using the smaller end of the 2–7 m range for 2006 RH120 to favor the photon hypothesis. Most of these sizes are estimates. We count the total usable area once. A device does not get a second source of thrust from a separate illuminated payload.

- **Ideal redirection** gives the device complete freedom to aim the outgoing light. The area budget measures intercepted sunlight at normal incidence.
- **Flat mirror** gives a perfectly reflecting sheet the same physical area. Tilting it reduces both the intercepted flux and the useful momentum transfer.

The entries below minimize the area across all allowed combinations of radial, transverse and orbit-normal acceleration. They are lower limits under the stated assumptions. They need not reproduce the central estimate.

| Object | Reference radius, m | Ideal redirection, disks | Flat mirror, disks |
| --- | ---: | ---: | ---: |
| 2016 NJ33 | 16 | 3.30 | 4.29 |
| 2003 RM | 230 | 2.72 | 3.53 |
| 2010 VL65 | 3 | 0.91 | 1.18 |
| 2005 VL1 | 11 | 0.73 | 0.95 |
| 2006 RH120 | 2 | 0.71 | 0.74 |
| 2010 RF12 | 4 | 0.24 | 0.31 |
| 1998 KY26 | 15 | 0 | 0 |

The zero for 1998 KY26 means the simultaneous ranges include zero acceleration. Negative central radial values for 2005 VL1 and 2003 RM cannot be supplied by instantaneous sunlight alone at any area. Both allow outward acceleration once uncertainties are included. Several radial measurements are weak, so using the best fit alone would change the answer sharply.

## A test that can change the verdict

At the reference size and density, 2010 VL65 requires sideways force at least **0.911 times** the momentum arriving each second on a sun-facing disk. An ideal redirector can reach 1. A flat mirror can reach only 0.770. The ideal device also requires an outward radial coefficient of **0.333 to 0.800** in units of $10^{-10}$ au/day² if the existing sideways lower bound holds. A new fit entirely outside that radial range would reject this one-disk model under the same assumptions.

Physical measurements matter just as much. At a 3 m radius the flat mirror becomes compatible below about **845 kg/m³**. Above about **1,097 kg/m³** even ideal redirection fails. For 2006 RH120 choosing the upper radius of 7 m multiplies the two area requirements by 3.5. No mass or density is measured here. [Size and density variations](sizes.csv) show how the requirements scale.

Inflating all quoted errors by 50% leaves only 2003 RM above one disk for ideal redirection and also permits 2010 VL65 for a flat mirror. Even doubling them leaves 2003 RM at 2.53 disks for ideal redirection. These are conditional comparisons to the 2023 table. They are not updated orbit solutions.

## What can mimic the signal?

Gas can carry far more momentum per unit kinetic energy than light. At 500 m/s, an optimally directed jet would need at least about **0.019 g/s for 2016 NJ33** and **2.59 g/s for 2003 RM** to cover the gap after giving an ideal one-disk redirector the most favorable force. This describes the smallest remaining force under these assumptions. Neither jet was observed here. [An outflow-only calculation](outflow.csv) instead uses the central sideways accelerations. Neither calculation models volatile supply or the heat of sublimation.

We simulated 100,000 seven-object surveys at a time with the devices operating at maximum sideways force. For ideal redirection along the orbit normal, 1.84% of surveys falsely rejected at least one valid device. If the true errors were 50% larger than quoted, that rate reached 31.94%. With correctly scaled errors and an added sideways force equal to 25% of the device maximum, the mean rejection rate per object was 29.0% in the normal direction and 92.1% in the transverse direction. The two directions have very different precision. [Survey checks](trials.csv) · [Object sensitivity](power.csv)

These figures describe a model test, including how often it wrongly rejects a valid device. They cannot give the probability that a passing object is technological. The input sample was already selected for unusual motion. No survey prevalence or selection-adjusted discovery significance follows.

## Reproduction

Start in this folder with a clean Python 3.12.16 environment, GNU checksum tools and Poppler's `pdftotext` (tested with 25.03.0). Keep assertions enabled. The first script fetches the 1.6 MB article and verifies its digest. A copy of that exact version in the replay folder named `dark.pdf` also works.

```bash
set -eu
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in recoil forward calibrate figure
do
    python3 -B "../$step.py"
done
for output in forward.csv limits.csv outflow.csv power.csv sizes.csv trials.csv area.svg
do
    cmp "$output" "../$output"
done
```

A fresh download reproduced the six CSVs and graphic byte for byte. Two PDF readers agreed on the measurements and a separate forward calculation verified all 14 baseline minima. Last digits can vary across platforms. The [design note](plan.md) records a retrospective pilot. We did not retrieve newer fits or use additional targets. A future independent test should use fresh astrometry, the full orbital covariance, a specified mass and a preselected competing outflow law.

GPT-6 developed the hypothesis, wrote and ran the code, verified the calculations and drafted the report for @moussan. This independent study has no SETI Commons assignment, submission ID or peer review.
