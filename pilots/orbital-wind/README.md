# How much of a binary clock's orbital decay could a wind offset?

Moussa El Najmi (@moussan) · 26 December 2026 · Independent methods supplement to [C-00112](https://seticommons.org/contributions/112). OpenAI Codex (GPT-6) assisted with design, calculations, code, testing and writing. No claim of formal acceptance or evidence of technology.

## Why measure a partial wind?

A fast isotropic wind escaping from a white dwarf in a detached binary can widen its orbit. In the adiabatic Jeans approximation, matching the magnitude K of quadrupole orbital decay takes W1 = M K/(2 P) for total mass M and orbital period P. Let f = W/W1. An electron column peaked at superior conjunction would trace a smooth, transparent, ionized outflow. Only under those assumptions, with one electron per proton mass and terminal speed 3000 km/s, would its peak-to-trough dispersion measure A equal f D1.

[Liu et al.](https://arxiv.org/abs/2009.12544), Table 1 and Eq. 23, give published parameters for J1909−3744. Its orbital decay magnitude of 2.79 fs/s is much smaller than the uncertainty of the parallax-based intrinsic period derivative (about 7.9 fs/s). Full compensation would move the expectation only 0.35 standard deviations. The original 3-sigma timing criterion has no useful power. Drop that gate and target a continuous radio upper limit, including weak partial winds. No J1909 wideband measurement or timing file was opened.

The predicted D1 is 0.18822 pc cm⁻³ (781 μs at 1 GHz), from the integral of an inverse-square wind along a ray starting at the pulsar. For s = sin(i) the conjunction contrast in dimensionless column is 2 asin(s)/sqrt(1−s²). The smallest and largest of eight mass and inclination corners give 0.18195 and 0.19478. The corners are diagnostic, without a joint probability interpretation. The conjunction scale is about 22 minutes, so exposure averaging matters.

At f = 1 the launch power exceeds the passive intercept by about 103 times. The wind momentum ratio η = W1 v c / Lsd is 0.080. In a toy spherical truncation at the head-on pressure-balance radius a sqrt(fη)/(1+sqrt(fη)), the whole line of sight misses the free wind for f below 0.057. Real shocks are asymmetric. The radio observable alone cannot exclude arbitrary mass loss. A natural wind can produce the same trace.

## Pilot reanalysis

Use J1012+5307 alone. After averaging within receiver/backend and integer day, subtract means within each instrument and fixed block with three or more occupied days. Compute the slope of dispersion on the orbital template in each block. The pilot retains the original instantaneous phase convention. The shift by a quarter orbit is a control. See [per-block sufficient statistics](blocks.csv) and [all numerical results](summary.json).

| Days per block | Blocks | Fitted DM amplitude | Upper fraction, all blocks | Upper fraction, alternating groups |
|---|---:|---:|---:|---:|
| 180 | 26 | −0.0020853 | 0.00235 | 0.00396 |
| 360 | 13 | −0.0015595 | 0.00241 | 0.03623 |

Amplitudes are in pc cm⁻³. These are exploratory conditional bounds. The longer grouping changes both the means and the retained days. It shows the cost of very few independent blocks.

For J slopes let k be the smallest integer with the upper binomial tail P(Bin(J,1/2) ≥ k) ≤ 0.05. Use the kth smallest slope as an upper bound, clipped below at zero. Under a common nonnegative median with independent errors, exceeding that bound requires at least k strictly low estimates. Each has probability at most one half. Independence permits a binomial upper bound even with unequal errors or ties.

To guard against dependence between neighbours, split chronologically occupied blocks into alternating groups and use the larger of the two bounds. If the sequence is 1-dependent, each group is internally independent. No independence between groups is needed because a false exclusion requires both to fail. This does not guarantee coverage with persistent correlated plasma noise.

Each simulated pair in the JSON gives false exclusion counts for all blocks and the alternating bound, respectively. Use 100,000 unit Gaussian sequences of length J per setting, independent or with a first-order autoregression in occupied-block order. At lag-one correlation 0.6 the 180-day procedure changes from 15,198 to 4,867 false exclusions. These are illustrative error processes, not an empirical noise calibration. The positive displaced-template slope also warrants caution. No confirmatory exclusion follows.

## Reproduction

Use Python 3.12.16, NumPy 2.3.5 and pyerfa 2.0.1.5. Download the [NANOGrav 12.5-year v4 archive](https://data.nanograv.org/static/data/NANOGrav_12yv4.tar.gz) separately (43.5 MB). From a fresh directory run the following with appropriate paths.

```sh
python /path/to/radio.py /path/to/NANOGrav_12yv4.tar.gz
```

The script verifies the archive digest, reads two named J1012 files in memory, and writes blocks.csv and summary.json. No timing archive is redistributed. Pilot geometry and energy inputs follow [Ding et al.](https://arxiv.org/abs/2004.14668) and [Mata Sánchez et al.](https://arxiv.org/abs/2004.02901). For the radio release see [Alam et al.](https://arxiv.org/abs/2005.06495). For established orbital dispersion and wind constraints see [Freire et al., Appendix A](https://arxiv.org/abs/1205.1450). The target energy calculation uses the illustrative corrected spin derivative in Liu et al. and I = 10³⁸ kg m², independently of the radio normalization.
