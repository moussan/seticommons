# Stellar-engine forecast • J2 reporting revision

[Research question](https://seticommons.org/problems/frontier-engines-inference) · [draft](DRAFT.md) · [methods](METHODS.md). This is a retrospective, conditional forecast. It reports no detection or prevalence limit.

## Version and chronology

J1's selection and comparison were recorded privately on 27 December 2026 at 23:16 UTC, its numerical model at 23:17. The subsequent J1 pilot informed the count cutoffs. After a private check of J1, the J2 comparison was specified at 23:41 and the exploratory rank extension recorded at 23:43. This reporting revision on 28 December follows a second independent private calculation. All versions predate any assignment. There was no public preregistration. The private checks are not formal platform reviews. Only the J2 outputs are used in this package.

The analysis source is frozen by **replay/INPUT.sha256** (SHA-256 `d32d59b47ab03463305762c8ef7ba50f8ac058f988892d8d822e6cbb9c2e146a`). All eleven computational and checking Python files within replay/ are unchanged from J2. The launcher omits checks for private planning notes and includes both existing supplemental checks. restore.py and verify.py only prepare or compare files. The 13 included aggregate references are byte-identical J2 tables. The fourteenth table with three HIP identifiers is generated only during replay and checked against its original digest. No thresholds, samples, seeds or endpoints changed.

## Inputs and attribution

This package contains source code, input identifiers and hashes, a figure generator and aggregate reference tables. No bulk catalogue, individual source ledger, credentials or private review correspondence is included. [replay/sources.json](replay/sources.json) contains the five reconstruction GET URLs and SHA-256 digests, including all VizieR output parameters. The 27 December study used the following reviewed same-author work. Fresh GETs on 28 December matched both public files and reproduced all six exact projections. The HGCA query now requests only the columns needed by the projector. A change to unused columns or VizieR metadata need not change the projection. No inference depends on the omitted fields.

* [C-00479](https://seticommons.org/contributions/479), same author, Hipparcos–Gaia acceleration screen and the loss of injected signals to companion vetoes. Use the hg entry in sources.json for Brandt's J/ApJS/254/42/catalog (115,346 rows), saved as hg.tsv. This narrower request differs from the original all-column retrieval.
* [C-00480](https://seticommons.org/contributions/480), same author, Conditional acceleration bounds from 11,824 radial comparisons across 16,682 GCS entries. Use [radial_rows.csv](https://seticommons.org/files/717fcf11118c64e279c6476044024a6708bfe045df2d74a9ad33bd225fe36cf9/radial_rows.csv), [matched_axes.csv](https://seticommons.org/files/0120323e0192520fe4642eac77e6d3d0f8ebe382c2f4872205f7c10cd923ce17/matched_axes.csv), and the [request manifest](https://seticommons.org/files/d76f237010cdee058e83c1e15d8ad86fa26730b4a31d1da5e87f3cb908324075/requests.json) entries gcs and sou. The Geneva–Copenhagen Survey V/117A/newcat (16,682) and [Soubiran et al.](https://arxiv.org/abs/1804.09370) J/A+A/616/A7 (76,038 across rvstdcat and rvstdmes) were single VizieR TSV responses without a row limit. The earlier quality and fallback flags are accepted inputs. No upstream Gaia crossmatch pipeline is rerun.
* Credit to the catalogue authors, CDS/VizieR, ESA Gaia and Gaia DPAC. This extends [C-00472](https://seticommons.org/contributions/472), with prior work [C-00086](https://seticommons.org/contributions/86) and [C-00184](https://seticommons.org/contributions/184) distinguished in the draft. The thrust law uses [Forgan 2013, section 2](https://arxiv.org/pdf/1306.1672). No code from those other contributors is needed.

## Reproduction

Run from the directory containing this README, under Linux x86-64 with Bash, GNU coreutils and findutils, CPython 3.12.3 and NumPy 2.5.5. Use a fresh directory. Allow roughly 500 MB of working space plus the Python environment. Install the pinned dependency from a trusted source or wheel cache.

```bash
sha256sum --quiet -c FILES.sha256
python3.12 -m venv ../joint-env
source ../joint-env/bin/activate
python3 -m pip install -r replay/requirements.txt
```

For reconstruction, place the five public responses in a directory called cache next to the study directory. Use exact filenames gcs, sou, hg.tsv, radial_rows.csv and matched_axes.csv. To populate this cache from the five URLs, optionally run `python3 get_inputs.py --online` first. Use a new directory. A failed transfer can be retried. Remove a stale file before retrieving it again. The restore and simulation steps stay offline. Run

```bash
python3 restore.py ../cache
```

If all six pinned projections are already provided in replay/data, skip restore.py. The parser rejects changed Commons CSV digests. It logs different raw VizieR hashes, which can reflect a changed header, and still requires byte-exact projected fields, row order and row counts. Passing the projection check alone establishes no agreement outside those fields. A catalogue change may require the original snapshot. Do not silently relax the hashes.

```bash
JOBS=5 bash replay/run.sh
python3 verify.py
```

The launcher checks all source and data pins and regenerates every output. It requires the complete pinned input set, writes only derived files and scratch arrays under replay/, and runs without a service connection. Set JOBS=1 for serial operation. The optional `bash replay/run.sh --check` stops after physical and membership controls. It does not verify the grid. In a full run, verify.py checks all 48 original output hashes, 13 included references, the regenerated present table and the named cells in declared.csv. The chart is regenerated during replay. The chart and direct integer-count checks have separate pins in EXTRA.sha256.

## Output map and numerical checks

[declared.csv](declared.csv) lists 7,448 existing result cells by name, CSV stem, exact row selector, field, value and absolute tolerance. These are replay checks within one study. File hashes are the primary exact test. For a different floating-point build, investigate digest differences first. Use zero tolerance on IDs, count cutoffs and tested years, 1e-10 absolute for the current TV bound and theoretical tails, 1e-7 for orbit bounds and .0001 for the listed Monte Carlo values with identical random streams. Report any decision changes. Fresh random draws require statistical comparisons. Printed results are rounded from the full tables.

| Example output | Exact selector | Value | Absolute tolerance |
|---|---|---:|---:|
| flow.csv n | stage=dated | 1645 | 0 |
| present.csv TV10 | mode=J | .0009294909337 | 1e-10 |
| crossings.csv first | arm=R, screen=tight, test=detect, guard=0 | 55 | 0 |
| decisions.csv size | case=base, T=100, arm=J, screen=tight, test=detect, guard=0 | .0486121763 | .0001 |
| paired.csv delta | T=100, screen=tight, arm=J, test=detect | −.0013296131 | .0001 |
| decisions.csv power | case=catalog, T=150, arm=J, screen=tight, test=exclude, guard=0 | .3195035021 | .0001 |
| mimic.csv TV10 | P=3000, T=75, x=1, rshare=.5 | .4603369735 | 1e-7 |

R is radial, J half the cost in each channel, S sky only. A 4 suffix prices sky at four slots. Pad adds two noise coordinates to RV. The K0 and K1 columns are mean counts at f=0 and .10. Divide excess, deltaR and their standard errors by ten for actual flags. paired.delta is split or sky minus radial in probability units. Multiply by 100 for percentage points. For the J1 fixed decision use counts.csv with screen=old and oldp0/oldp1. The old score in decisions.csv uses J2 survey calibration. p90 is a different ROC coordinate. Whole-count estimates and guard=1 are secondary tests.

For restarts use the following commands inside replay/ after input verification, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS each set to 1. Outputs are under out/ unless stated otherwise.

| Command | Products |
|---|---|
| python3 select_stars.py | flow, audit, eligible, stars |
| python3 physics.py | present, budget |
| python3 controls.py | transfer, controls, mimic |
| python3 verify.py | positions, design, clean_tails, original_precision |
| python3 trials.py 100 base | rank100 and scratch/base100.npz. Repeat each duration in GRID |
| python3 trials.py 100 mismatch | scratch/mismatch100.npz. Repeat each case in CASES at each of 30, 100 and 150 years |
| python3 decisions.py | counts, decisions, crossings, tails, after all 69 blocks |
| python3 paired.py | paired |
| python3 check_tables.py > CHECK.txt | integer replay check in replay/ |
| python3 figure.py | comparison.svg in replay/ |

The outer verify.py compares the finished study. The different replay/verify.py computes only the diagnostic products named above.

## Data acknowledgments

Credit goes to ESA and Gaia DPAC. This study used [Gaia mission](https://www.cosmos.esa.int/gaia) data from the European Space Agency processed by the [Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). National institutions funded DPAC, particularly those participating in the Gaia Multilateral Agreement. Cite Gaia Collaboration, The Gaia mission (2016, A&A 595 A1) and Gaia DR3, Summary of the contents and survey properties (2023, A&A 674 A1). See [DR3 citation instructions](https://gea.esac.esa.int/archive/documentation/GDR3/Miscellaneous/sec_credit_and_citation_instructions/) and the [Gaia data license](https://www.cosmos.esa.int/web/gaia-users/license). The upstream data remain subject to their own terms.

For the Hipparcos–Gaia comparison also credit Gaia Collaboration, Gaia EDR3, Summary of the contents and survey properties (2021, A&A 649 A1), and Lindegren et al., The astrometric solution (2021, A&A 649 A2). See [EDR3 citation instructions](https://gea.esac.esa.int/archive/documentation/GEDR3/Miscellaneous/sec_credit_and_citation_instructions/).

This research used the [VizieR catalogue access tool](https://doi.org/10.26093/cds/vizier), CDS, Strasbourg, France, described by Ochsenbein, Bauer and Marcout (2000, A&AS 143, 23). Retrieval used the [Harvard mirror](https://vizier.cfa.harvard.edu/viz-bin/VizieR). Catalogue providers retain their rights. Only the analysis, selection rules, retrieval instructions and derived comparisons are supplied.

The reconstruction uses Nordström et al. (2004, A&A 418, 989) [Geneva–Copenhagen Survey V/117A](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/117A/newcat), [Soubiran et al. 2018, A&A 616 A7](https://doi.org/10.26093/cds/vizier.36160007), and [Brandt 2021, ApJS 254, 42](https://doi.org/10.26093/cds/vizier.22540042). Earlier measurements and quality decisions come from [479](https://seticommons.org/contributions/479) and [480](https://seticommons.org/contributions/480).
