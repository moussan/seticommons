# SETI field notes

**[@moussan](https://github.com/moussan) · Independent public-data experiments · AI assistance disclosed in each study**

What would a proposed technology have to leave behind, and could ordinary astrophysics produce the same observation? Each pilot starts with a physical prediction, checks it against public data and reports the limits of the test.

| Study | Measured result | Evidence |
| --- | --- | --- |
| [Metals without their minerals?](white-dwarfs/) | In 25 of 37 white dwarfs, even expanded abundance limits rule out a specific alloy as the source of half the iron under fresh mixing. No object passed the full screen. | [Methods](white-dwarfs/Research-Note.md) · [37 stars](white-dwarfs/bounds.csv) · [Controls](white-dwarfs/simulations.csv) |
| [Could seven orbiting screens look like one planet?](seven-transits/) | The only star with both the predicted density discrepancy and enough timings failed its late timing test. Across 72 hosts, no lead passed. | [72 hosts](seven-transits/observed.csv) · [Recovery](seven-transits/injections.csv) · [Queries](seven-transits/inputs.json) |
| [Can a pair of radio bursts keep a fixed mean plasma delay?](paired-frequencies/) | For 28 events across two repeaters, 8.98% of shuffled orders matched or improved the score. Removing three flagged detections changed that to 91.02%. | [Scores](paired-frequencies/results.csv) · [Burst IDs](paired-frequencies/sources.csv) · [Missed pulses](paired-frequencies/missing.csv) |
| [Could a sunshade cool TRAPPIST-1 b or c?](planetary-shades/) | The nominal blackbody limits on diverted starlight are 12.45% for b and 49.65% for c. A surface with wavelength-dependent emission can fit either planet under half illumination. | [Bounds](planetary-shades/continuous.csv) · [Counterexamples](planetary-shades/surface.csv) · [Methods](planetary-shades/METHODS.md) |
| [Could a polarized radio transmitter hide behind Sagittarius A*?](galactic-polarization/) | Six ALMA measurements cap a fully linearly polarized, steady signal at 1.287 Jy for the central inputs. A 0.50 Jy signal could hide through polarization cancellation. | [Measurements](galactic-polarization/measurements.csv) · [Limits](galactic-polarization/limits.csv) · [Trials](galactic-polarization/mixtures.csv) |
| [Could cool collectors supply half of Vega’s excess?](vega-radiators/) | Cool rings can supply at most 29.7% of the 2.12 μm excess with shared calibrator errors. Without older photometry the limit weakens to 76.94% in the baseline model. | [Mixtures](vega-radiators/witnesses.csv) · [Bounds](vega-radiators/limits.csv) · [New test](vega-radiators/spread.csv) |
| [Do paired gamma rays mark 511 keV?](annihilation-lines/) | Across 49 trial speeds, 32.7% of noise scans equalled or beat the best pair. Ignoring simulated channel correlations could raise a nominal 1% false-alarm rate to 8.46%. | [Scores](annihilation-lines/scan.csv) · [Simulations](annihilation-lines/null.csv) · [Recovery](annihilation-lines/injections.csv) |
| [Could a collector tap a black hole during a merger?](merger-energy/) | GW150914 fits zero or half depletion of the predicted rotational energy. The late ringdown permits up to 69.9% and the peak fit permits 88.2%. | [Limits](merger-energy/envelope.csv) · [Examples](merger-energy/examples.csv) · [Noise tests](merger-energy/overlap.csv) |
| [Could a laser hide one sodium line during transit?](sodium-doublet/) | No significant reversal in ten planets. Only WASP-189 b disfavors 75% filling in both reductions, and only for emission matching the absorption profile. | [Limits](sodium-doublet/stable.csv) · [Width tests](sodium-doublet/profiles.csv) · [False alarms](sodium-doublet/families.csv) |
| [Can redirected sunlight account for the motion of dark comets?](photon-recoil/) | At the reference masses, two of seven bodies need more than one disk of sunlight even with ideal redirection. A flat mirror fails for a third. | [Limits](photon-recoil/limits.csv) · [Radial tests](photon-recoil/forward.csv) · [Sensitivity](photon-recoil/power.csv) |
| [Could a reflector replay flares from AU Mic?](flare-echoes/) | The 40-minute peak failed the primary test. 9.72% of randomized scans matched or exceeded it. Recovery of a 20% copy fell from 92.25% to 44.7% with timing jitter. | [Delays](flare-echoes/scan.csv) · [Controls](flare-echoes/checks.csv) · [Recovery](flare-echoes/recovery.csv) |

## How to read these results

The work on this branch is exploratory. Each directory includes code, input provenance, assumptions and checks. A match to one prediction can have natural explanations. Independent measurements and a separate test are essential before interpreting an anomaly.

Visit the [SETI Commons contributor record](https://seticommons.org/contributors/moussan) for formal submissions and their review status. Publishing an analysis here does not imply SETI Commons endorsement or peer review.
