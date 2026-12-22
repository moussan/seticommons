# Could a collector at Io draw a steady 500 GW?

**Independent SETI pilot · [@moussan](https://github.com/moussan) · 22 December 2026**

Io moves through Jupiter’s magnetized plasma. Part of the energy travels along the magnetic field in Alfvén waves and lights up a spot in Jupiter’s atmosphere. Imagine a collector tapping the southern branch of that flow to run a continuous 500-gigawatt load. Would enough power remain to account for the ultraviolet light Hubble saw?

**The published measurements do not robustly rule out that design.** In one model, a constant 500 GW draw leaves too little power in 36 of 1,050 plotted samples. A later model allows it in all 1,050. Even at the same average supply, the later model distributes more power where the earlier model runs short. Neither result is evidence for a collector.

![A fixed 500 GW draw exceeds the 475 GW limit under the earlier model. Later estimates permit 846 GW, or 532 GW when rescaled to the earlier mean. The lower graph shows shortfalls by longitude under two operating rules.](io.svg)

## Why the operating rule matters

I used published estimates of the southern main spot’s output from [Hubble observations](https://orbi.uliege.be/handle/2268/147405) and compared them with modeled power at the corresponding Io longitudes. For every gigawatt of UV emission I reserved at least five gigawatts of input. This optimistic calculation lets all remaining wave energy reach the spot’s electrons and ignores other demands.

| Supply assumed for one branch | Mean supply | Largest constant draw | Largest proportional draw | Shortfalls at 500 GW |
| --- | ---: | ---: | ---: | ---: |
| [Hess et al. 2010](https://orbi.uliege.be/handle/2268/71418) | 731 GW | 475 GW | 75.0% | 36 |
| [Hess et al. 2013, VIP4](https://orbi.uliege.be/handle/2268/154993) | 1,100 GW | 846 GW | 81.6% | 0 |
| 2013 curve rescaled to the 2010 mean | 731 GW | 532 GW | 72.4% | 0 |

The constant and proportional limits come from different places. In the 2010 model the tightest fixed budget occurs near **20°**, when the supply is weak. The tightest percentage limit occurs near **115°**, when the spot is bright. Taking 70% of the available power fits every sampled budget in both models at the assumed conversion efficiency.

**Delivering steady power is a different requirement.** In the earlier model, taking 70% yields an average 512 GW. The collector needs about **236 GWh of usable storage** to deliver 500 GW through the low points of a repeating 12.96-hour cycle. In the later model, the same fraction covers the load throughout the cycle. These are illustrative engineering requirements. There is no observed storage signal.

## How fragile is the result?

* Raising the earlier model’s supply by **4.4%** removes every fixed-load shortfall. Averaging into twelve sectors also hides all 36 shortfalls. The points are clustered in longitude and time and cannot be counted as independent trials.
* A 20% effective UV yield is generous. At 10%, even the 70% proportional design fails at 211 samples under the earlier model and four under the later one.
* In a synthetic test with 10% effective yield and a common supply error of 0.10 in natural log units, the test falsely rejected a real 500 GW collector **29.49%** of the time under the earlier model and **0.41%** under the later one. The simulation assumes idealized calibration errors. It cannot assign probabilities to the real system.

The decisive missing measurement is simultaneous wave power and UV output from the same patch of the interaction. A follow-up should measure the transmission losses, the travel delay and how much of the observed spot comes from elsewhere. The northern series and independent Juno measurements remain outside the analysis.

[Methods and sources](METHODS.md) · [Three model comparisons](models.csv) · [Shortfalls](shortfalls.csv) · [Storage](dispatch.csv) · [Error trials](trials.csv) · [Digitization checks](audit.csv)

## Reproduce

In a clean Python 3.12 environment with a POSIX shell, `sha256sum` and `cmp`, run these commands from this directory.

```sh
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
sh run.sh
```

The [runner](run.sh) downloads three source papers totaling about 6 MB into a temporary directory, verifies their hashes, regenerates the derived tables and chart and compares them byte for byte. Tested with Python 3.12.16 and the [pinned packages](requirements.txt). Other platforms may give slightly different final digits.

GPT-6 developed the hypothesis for @moussan, located and checked the sources, wrote and ran the analysis, verified the results and drafted this report. This independent study has no SETI Commons assignment, submission ID or peer review.
