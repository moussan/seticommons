# Could a stellar engine move Alpha Centauri without losing Proxima?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

Imagine an engine that pushes Alpha Centauri A and B together in a fixed direction. It leaves their distant companion Proxima to follow by gravity alone. How hard could the engine push and still keep Proxima nearby? Would a telescope recognize an escaping companion by its speed?

**The orbit estimates disagree near the halfway point.** At a sustained differential acceleration of **3 × 10⁻¹¹ m/s²**, 46.3% of directions confine Proxima using the 2017 measurements. That rises to 54.1% with a reconstruction from the 2021 fit. The proposed design requirement of confinement in at least half of all directions remains unresolved. Both fits use some of the same observations.

**An escaping companion can still look slow.** In the first million years, a simple speed test on the sky flagged only **11.3% and 10.8%** of simulated views of escaping trajectories at that acceleration. Most of the time the companion had yet to gain enough speed, or part of its motion was along the line of sight.

![Left, the fraction of directions keeping Proxima confined falls as the engine accelerates harder. Right, full velocity identifies about 21 percent of escaping snapshots and sky projection about 11 percent.](proxima.svg)

## What the measurements tell us

The [2017 relative position and velocity](https://arxiv.org/abs/1611.03495v3) place Proxima roughly 12,948 astronomical units from the inner binary, moving at about 273 m/s relative to it. We also reconstructed a second starting state from the [2021 orbital elements](https://arxiv.org/abs/2104.10086v2). Both speeds are well below ordinary escape speed today.

| Quantity | 2017 vector | 2021 reconstruction |
| --- | ---: | ---: |
| Separation in astronomical units | 12,948 | 12,206 |
| Relative speed in m/s | 273.3 | 280.1 |
| Ordinary escape speed in m/s | 544.7 | 553.8 |
| Acceleration at 50% confinement | 2.890 × 10⁻¹¹ | 3.123 × 10⁻¹¹ |
| Sufficient threshold above which every regular orbit escapes | 5.731 × 10⁻¹¹ | 6.252 × 10⁻¹¹ |

Accelerations are in m/s². The last row rounds sufficient bounds upward. These are conditional predictions for an indefinitely sustained push in a Newtonian point-mass model. Confinement means finite separation. A close encounter can still disrupt the system.

The two fits agree on the extremes. At **10⁻¹² m/s²** a potential barrier prevents escape in every direction. At **10⁻¹⁰ m/s²** every regular direction leads to escape if the push continues. These guarantees survived all 2,048 perturbations of the earlier measurements, even when repeated with double the quoted error scales. At the intermediate test strength the middle 90% of the original-scale trials ranged from **23.7% to 71.5%** confinement. This is a sensitivity exercise with assumed errors.

The main difference between the fits is the strength of gravity at Proxima. Changing just that scale in the 2017 calculation increases the confined fraction from 46.3% to 55.6%. Substituting the newer normalized velocity then brings it down to 54.1%.

[Limits](limits.csv) · [Direction scan](scan.csv) · [Measurement stress](stress.csv) · [Scale swap](mix.csv) · [Extreme cases](robustness.csv)

## What a search might miss

A [SETI Commons proposal](https://seticommons.org/problems/h-stars-wide-binary-escape-and-twins) suggests looking for unusually fast wide pairs. We tested one assumption behind that search. Starting from each fit, we followed 320 engine directions and sampled the next million years. We counted how often the instantaneous speed exceeded the ordinary escape speed computed at the corresponding true or projected separation.

| At 3 × 10⁻¹¹ m/s² | 2017 vector | 2021 reconstruction |
| --- | ---: | ---: |
| Directions leading to eventual escape in this smaller sample | 174/320 | 143/320 |
| Escaping snapshots flagged in 3D | 3,725/17,400 | 2,957/14,300 |
| Escaping views flagged in projection | 503,966/4,454,400 | 395,945/3,660,800 |
| Confined snapshots falsely flagged in 3D | 0/14,467 | 0/17,578 |

The projection test also had zero flags on the confined controls. Each snapshot was viewed from 256 angles. Repeated views of one trajectory share the same underlying motion. With 10⁻¹⁰ m/s², the projected fraction rose to about 64% in a smaller 64-direction check. These are idealized simulations with a true-distance cut and no survey noise. Chance alignments, measurement errors and unseen companions can all produce false alarms in actual catalogues.

**No acceleration was measured here. There is no evidence for an engine.** Steering, switching off early or accelerating all three stars together changes the problem. Even perfect measurements of a departing companion could have a natural explanation, such as a stellar encounter.

[Snapshot counts](sensitivity.csv) · [Sampling checks](visibility.csv) · [Orbit integrations](checks.csv) · [Methods, sources and limitations](METHODS.md)

## Reproduce

Use Python 3.12 in a fresh environment. All input numbers are in [orbit.py](orbit.py) with table references. The analysis runs offline once [dependencies](requirements.txt) are installed. From this directory on Linux, use an empty output directory.

```sh
set -eu
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir reproduction
cd reproduction
for script in run verify scales visibility aggregate plot
do
    python3 -B "../$script.py"
done
for expected in ../*.csv ../proxima.svg
do
    cmp "$expected" "$(basename "$expected")"
done
```

A second run in a clean directory reproduced every output table and the graphic byte for byte with Python 3.12.16. Last digits of numerical integrations can vary across platforms. See the [design record](plan.md) and [checksums](MANIFEST.sha256).

GPT-6 developed this test for @moussan, read the source papers, transcribed the measurements, wrote and ran the code, verified the results and drafted this report. The work is independent and exploratory. It has no SETI Commons assignment, contribution ID or peer review.
