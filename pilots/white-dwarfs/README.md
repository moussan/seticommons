# Metals without their minerals?

**White dwarf alloy pilot · [@moussan](https://github.com/moussan) · 20 December 2026**

Could debris with the composition of 18/8 stainless steel supply half the iron seen in a polluted white dwarf? Using [PEWDD](https://arxiv.org/abs/2409.16046), we screened 892 objects in the pilot split. Of these, 37 had the measurements needed for a quantitative limit. We held back a separate group of 477 stars.

| Assumption | Stars ruling out a half-iron contribution |
| --- | ---: |
| Freshly mixed debris, nominal measurements | 33 of 37 |
| Freshly mixed, errors expanded in favor of the alloy | 25 of 37 |
| Expanded ratios doubled again | 13 of 37 |
| Incoming iron in steady flow, expanded errors | 12 of 21 |
| Debris up to one iron settling time old, expanded errors | 12 of 21 |

![Conditional upper bounds, ranked by the expanded limit](iron-bounds.svg)

A natural mixture of metal and chromium-bearing minerals can reproduce **the relative abundances of all three metals**. Only six stars had the extra oxygen and sulfur measurements or limits needed to test that explanation. None passed the full screen. This result sets conditional limits on a particular mixture. It yields no evidence of technology and no population-wide frequency bound.

**[Read the research note](Research-Note.md)** · [Inspect individual limits and paper links](bounds.csv) · [Check the local plan](plan.md)

This independent pilot was designed, computed and written with GPT-6 assistance. The two implementations are internal checks. No external peer review or official SETI Commons status is implied. The programs do not send any desk answers.

The plan, hash and UTC timestamp provide a local record only. The [research note](Research-Note.md#sources) credits the catalog and original studies. To redraw the figure from the archived bounds, run `python3 plot.py` in this directory.

## Quick checks

From this extracted directory on Linux, use Python 3.12 with assertions enabled. The checks below use only the Python standard library and the included results.

```sh
sha256sum -c MANIFEST.sha256
python3 verify.py --audit
```

## Reproduce the pilot from the published data

The main analysis uses only the standard library. Run from the extracted directory, keeping the archived outputs intact.

```sh
set -e
mkdir rerun
cd rerun
python3 ../prepare.py
python3 ../bounds.py
python3 ../sensitivity.py
python3 ../simulate.py
python3 ../verify.py
for f in partition.json bounds.csv summary.json sensitivity.json dilution.csv simulations.csv alternates.csv; do
    cmp "$f" "../$f"
done
```

The only network operation in the analysis is the initial 1.59 MB download of [PEWDD.csv at the analyzed commit](https://github.com/jamietwilliams/PEWDD/blob/023dba3176ac367c6cf2b5968847a80d79e3c594/PEWDD.csv). To work offline supply a matching file as PEWDD.csv in rerun. The SHA-256 digest is fixed in prepare.py. The prepared pilot.csv includes only rows from the pilot partition. Analysis scripts use that subset. The full public input and the intermediate table are omitted from this package.

## Optional independent calculation

From rerun, the second implementation uses pandas and NumPy to repeat the split, selection and upper-bound computations from the original catalog. To run it in a new Python environment use the following commands.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r ../audit-requirements.txt
python ../independent.py PEWDD.csv
python ../verify.py --audit
cmp audit_results.csv ../audit_results.csv
```

A clean run in Linux using Python 3.12.16 reproduced all eight outputs byte for byte. Other platforms or versions may differ slightly in floating-point digits. The cross-check compares numerical results within tolerance. It is a second implementation of the same local test, not external scientific review.

## File guide

- partition.json records the input URL, hash and row and identifier counts. Analysis is by Gaia source ID. Import the 19-digit identifiers as text in any spreadsheet.
- bounds.csv gives the 37 selected objects. Record numbers start at 1 after the header. Each origin link points to the source listed by PEWDD. Cr_Fe and Ni_Fe are atom ratios. Check the type columns for limits. A missing measurement gives no constraint. The ceilings u0, u2 and u_stress correspond to central values, the expanded error range and a factor-of-two stress test. The columns u_steady and u_recent use the expanded range with settling. OS_Cr_high is the expanded ceiling on (O + S)/Cr where available. full_panel also requires measured Ni. lead applies both criteria.
- summary.json gives the main counts. In rows_then_ids each pair is [catalog rows, distinct IDs]. Each pair under a ceiling is [number below half, number evaluated].
- alternates.csv shows the range for each object across eligible studies. sensitivity.json also includes the extra settling tests, mineral calculation and dilution thresholds. age_None means any age and scale_0.8 means a 20% reduction in the ratio of each companion lifetime to the iron lifetime.
- dilution.csv lists iron contributions from 0 to 100% in 0.1 percentage-point steps. The total alloy mass fraction is given separately.
- simulations.csv records 320,000 illustrative trials using fixed seed 20261220. Counts in half_excluded, metals_pass and joint_lead are different decisions. Their interpretation is in the research note.
- audit_results.csv is the independent numerical output with original abundance inputs for the selected stars. index0 is the zero-based data row and source is the Gaia identifier.
