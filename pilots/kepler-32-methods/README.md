# Can ordinary periodic signals pass the 32-orbit transit test?

**Moussa El Najmi · 26 December 2026 · Independent methods supplement to [C-00111](https://seticommons.org/contributions/111)**

No observed host passed. A new implementation reproduced the historical pilot, including all 100 two-frequency false matches. The strongest improvement below rejects those examples, but also loses genuine injections and fails a six-frequency challenge. **Keep this as candidate screening. There is no evidence for technology and no physical population limit.**

This is supporting research for an existing project, not a new pilot, formal revision or referee decision. All calculations use only KOI numbers below 200. No reserved light curve or catalogue entry was fetched by this work. The new filters are exploratory. Nothing here replaces the original plan or retrospectively preregisters an analysis.

## What repeated

We re-queried [Holczer et al. 2016 via VizieR](https://doi.org/10.26093/cds/vizier.22250009), tables 2 and 3. Of 25,667 rows on 139 KOIs and 90 hosts, 7,769 were missing or invalid and another 1,483 flagged or duplicated. Of 16,415 usable rows, 11,632 remained in 433 blocks on 36 separate hosts. There were 17 odd and 19 even block counts. The strongest score was 0.41992664 on KOI 3.01 at phase 8. Of 19,999 rotations, 6,792 equalled or exceeded it. The plus-one diagnostic is 0.33965. The rotation law is not justified as a model of the sky.

With two equally strong waves at 11 and 13 cycles per 32 orbits, the counts fell from 32,878 above the score floor to 28,559 after the single-wave comparison, 24,387 after removing individual harmonics and 100 after all 105 pair comparisons. KOIs 107.01, 115.01 and 153.02 contributed 21, 67 and 12 respectively. The [100 cases](report/pair_passes.csv) include both phase indices. The [single-wave controls](report/total_continuous.csv) distinguish continuous phases from block resets. All nine continuous controls and six reset controls failed after single-wave removal.

## What changed

The first extra check removes harmonics 5, 11 and 13 together from each block at the original winning phase. It eliminates the original pair examples at the historical cutoff. A separate test fits every choice of five harmonics and requires evidence for the code against **every** choice. The last two columns estimate residual scatter separately in each fit. Both retain all historical gates and the historical cutoff. They are alternative noise assumptions.

| Trial | Trials | Historical | Extra three removed | Five-frequency test, diagonal | Five-frequency test, correlated |
| --- | ---: | ---: | ---: | ---: | ---: |
| Observed hosts | 36 | 0 | 0 | 0 | 0 |
| Code at A = 0.05, exact phase | 1,152 | 956 | 834 | 574 | 566 |
| Two waves, all phase pairs | 36,864 | 100 | 0 | 0 | 0 |
| Three aligned waves | 1,152 | 756 | 0 | 0 | 0 |
| Five aligned waves | 1,152 | 938 | 899 | 0 | 0 |
| Six aligned waves | 1,152 | 941 | — | 704 | 670 |
| Six shifted by 0.01 cycles per 32 | 1,152 | 883 | — | 575 | 555 |

The two- and three-wave zeros in the last columns follow from a stronger numerical certificate for any amplitude or phase on those frequencies. See [derivation](METHOD.md). Dashes mean no comparison run. The exact-phase column measures recovery, while nuisance rows count **any** winning phase. Phase trials reuse the same underlying targets. They are deliberately difficult counterexamples, not independent draws from an astronomical population.

| Code amplitude | Historical exact | Extra three exact | Five-frequency diagonal exact | Five-frequency correlated exact |
| ---: | ---: | ---: | ---: | ---: |
| 0.005 | 309 | 134 | 5 | 1 |
| 0.010 | 542 | 418 | 100 | 96 |
| 0.020 | 676 | 590 | 325 | 312 |
| 0.050 | 956 | 834 | 574 | 566 |
| 0.100 | 1,138 | 1,030 | 750 | 714 |

All denominators are 1,152. With published errors treated as exact scales instead, the five-wave challenge leaves 8 or 26 passes. Estimating a host-specific scale matters. The six-wave result prevents extending the qualified five-wave claim to arbitrary stellar variability. An eight-odd-frequency model can reproduce the 32 signs exactly, so extending this test indefinitely would destroy identifiability.

## Separate experiment with simulated thresholds

Using the real times, masks and errors, we simulated 19,999 full catalogues to calibrate the score **after** all vetoes. We evaluated 4,096 fresh catalogues under the same specified generator. This exercise covers the historical gates and the extra three-wave check only. It does not validate the five-frequency test or the actual noise distribution.

| Gates | Cutoff | Null families with any pass | Exact binomial 95% interval | Occupied any-phase recovery at A = 0.05 |
| --- | ---: | ---: | ---: | ---: |
| Historical | 0.31554 | 36 / 4,096 | 0.62–1.21% | 96.98% |
| Extra three | 0.24164 | 40 / 4,096 | 0.70–1.33% | 93.62% |

These more permissive thresholds let **304 and 235** of the paired challenges through. Even the new check cannot claim immunity at a different cutoff. Both simulated thresholds still yielded zero observed passes. The [joint zero-event inversion](METHOD.md) returns 8.72% and 9.08% in this simulation exercise. The data-generating assumptions are unverified and the targets selected, so neither number estimates how common transmitters are.

## Reproduce

Use Python 3.12.16 with NumPy 2.3.5 and SciPy 1.17.0. Run in a fresh copy of this directory.

```sh
python3 -m pip install numpy==2.3.5 scipy==1.17.0
sh run.sh
```

[Catalogue client](catalogue.py) downloads about 2.5 MB, filters **at the server** and verifies SHA-256 over sorted nonblank data lines with LF endings. If retrieval via Python is unavailable, save the two restricted URL responses from that file as inputs/table2.tsv and inputs/table3.tsv. Stop if either hash fails. This is a new fingerprint of the December 26 retrieval. It cannot authenticate the December 20 bytes. Raw catalogues stay local. Only original code, summary measurements and derived outputs are included. Credit CDS/VizieR and [Holczer et al.](https://doi.org/10.3847/0067-0049/225/1/9).

- [Detector](detector.py) · [Replay](replay.py) · [Observed scores](report/observed.csv) · [Injection results](report/total_code.csv) · [Drift](report/drift.csv)
- [Simulations](simulate.py) · [Calibration](report/simulation.csv) · [Host rates](report/sim_hosts.csv) · [Inversion](report/inversion.csv)
- [Stress tests](challenge.py) · [Odd and even splits](report/totals.csv) · [Fixed-scale comparison](robust.py) · [Studentized test](student.py) · [Host results](report/student.csv)
- [Statistical details](METHOD.md) · [Mechanism and closest precedents](PRIOR.md)

Do not use the remaining KOIs for tuning. Before any confirmatory work, freeze a separate prospective plan, exclude all development hosts and previously inspected examples, validate the noise and selection process on independent data, and require timing, duration, centroid and raw photometry checks on any survivor.

Moussa El Najmi directed the work. OpenAI Codex (GPT-6) assisted with the analysis, literature checks, software, verification and writing.
