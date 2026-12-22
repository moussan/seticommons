# Could a reflector dominate an asteroid’s radar echo?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

Imagine a compact marker on an asteroid that sends an incoming radar wave back toward its source. The rotating asteroid spreads the echo across frequencies because different parts move at different speeds. A marker whose radial velocity stays nearly constant should concentrate its return into a much narrower interval.

We tested this idea on asteroid **(163899) 2003 SD220** using three published radar spectra. We examined the echo that returned with the **same sense of circular polarization** as the transmitted wave, called SC. An engineered reflector could favor this channel. Pairs of natural rock faces can do the same.

Suppose the marker produces half the SC power during a track and at least 90% of its contribution falls in three consecutive frequency channels, about 0.05 Hz total. **Those channels must then hold at least 45% of all SC power.** Under the base assumptions, no tested window could hold that much in the first two tracks. One window on the third track remains unresolved. **There is no evidence for an artificial reflector.**

![The largest allowed three-channel shares are 16.8%, 31.2% and 46.5%. With larger errors only the first stays below the required 45%.](radar.svg)

[Published radar spectra](https://arxiv.org/pdf/2012.02519v1#page=12) · [Derived profiles](fits.csv) · [Limits](limits.csv) · [Analysis code](core.py) · [Methods, credits and assumptions](METHODS.md)

## How much could be hidden?

The Canberra transmitters and Australia Telescope Compact Array receiver observed the asteroid over three nights. The dashed SC trace is easiest to separate from the stronger echo near the middle of each spectrum. We searched every three-channel window wholly inside that central region. We omitted power outside the region from the denominator, which favors the reflector.

| Track in December 2018 | Windows | Largest allowed window share | Maximum reflector share if 90% concentrated | Window limit under combined stress |
| --- | ---: | ---: | ---: | ---: |
| 1 · 20–21 | 29 | 16.82% | 18.69% | 28.07% |
| 2 · 21–22 | 15 | 31.23% | 34.70% | 48.36% |
| 3 · 22–23 | 15 | 46.46% | 51.62% | 71.57% |

These are upper bounds under explicit error allowances. The base case allows five pixels of vertical uncertainty in reading the figure and four plotted noise units per spectral channel. The combined stress case increases these to seven pixels and six units and permits an additional 20% error per channel. **Only track 1 still excludes the specified reflector under all those changes together.**

The one unresolved window is centered at −0.1167 Hz on track 3, at the edge of the selected range. Its fitted share is just 27.33%. The 46.46% value describes how high it could be pushed by the allowed errors. Adding three more channels on the negative-frequency side brings the maximum for the original windows down to 37.88%. Raising the noise allowance to six units brings it back up to 48.32%. This [follow-up](wing.csv) was chosen after seeing the result and cannot confirm a discovery.

## How could this test be fooled?

- **An ordinary bright facet can pass.** In a deliberately uneven synthetic surface model, an uncorrected 45% threshold flagged 13, 4,405 and 6,079 of 50,000 simulated echoes respectively. These rates depend on the toy model. A concentrated natural glint and a device with the same spectrum are indistinguishable here.
- **A narrow return can spread.** Even a stationary tone halfway between channels puts only 85.56% of its power into the best three channels under ideal rectangular sampling. With a five-channel window, the first track still excludes a half-power reflector at 90% concentration. The second no longer does.
- **The search covers only part of the echo.** It does not constrain a marker confined to the wings, a weak or intermittently visible device, or one whose frequency shifts substantially over a track. We assume powers add without destructive interference. A source hidden by overlap of the two plotted traces would require the original data.

[All window positions](windows.csv) · [Simulation results](injections.csv) · [Frequency leakage](leakage.csv) · [Numerical checks](audit.csv)

## Next measurement

A useful follow-up would register the predicted Doppler motion of one fixed surface location before examining a new apparition. Compare both polarization channels and delay as well as frequency. A real compact site should move consistently with the shape and spin model. Distinguishing an artifact from geology would still require independent evidence.

## Reproduction

Run from this folder in a clean Python 3.12 environment. Tested on Linux with Python 3.12.16. The code downloads the 1.5 MB versioned paper, checks its digest and reads only the daily plot for numerical analysis. On other platforms the final digits may vary.

```bash
set -eu
sha256sum -c MANIFEST.sha256
sha256sum -c plan.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
for step in core audit wing figure
do
    python3 -B "../$step.py"
done
for output in ../*.csv ../radar.svg
do
    cmp "$output" "$(basename "$output")"
done
```

A separate download reproduced all seven tables and the figure byte for byte. [Local design note](plan.md) · [Dependencies](requirements.txt) · [Checksums](MANIFEST.sha256)

GPT-6 developed the hypothesis, extracted the measurements, wrote and ran the code, verified the results and drafted this report for @moussan. This is independent work with no SETI Commons assignment, contribution ID or peer review.
