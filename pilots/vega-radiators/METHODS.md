# Reproducing the Vega calculation

[Results](README.md) · [Input extraction](extract.py) · [Analysis plan](plan.md)

## Inputs and preservation

The source papers remain with their publishers and archives. The repository includes derived statistics, fitted results, original code and a figure. It omits the papers, their figures and their full tables. The [extractor](extract.py) verifies both source file hashes before reading selected numerical values.

- O. Absil et al., [A&A 452, 237–244](https://doi.org/10.1051/0004-6361:20054522), [CHARA copy](https://www.chara.gsu.edu/files/papers/2006_Absil_AA_452_237.pdf). Table 1 supplies the 12 S1–S2 observations on 13–15 June 2005, including calibrator terms. The measurement units are squared visibility times 100. Table 4 supplies the IRAS 12 μm excess and the reference K wavelength. The paper supplies the K uniform-disk diameter 3.202 mas, the 9,550 K temperature proxy and field response. We do not use its inferred 1.29% K excess as another datum.
- W. M. Liu et al., [ApJ Letters](https://doi.org/10.1086/423427), [arXiv source](https://arxiv.org/abs/astro-ph/0406587). We use the 4 m baseline, 10.6 μm wavelength and calibrated 0.2 ± 0.7% source null. The observable is destructive divided by constructive flux after calibration. We approximate this with an ideal interferometer, a central point source in the mid-infrared and no residual instrumental leakage.
- [Perrin 2003](https://arxiv.org/abs/astro-ph/0301140) describes shared calibration errors. [Aufdenberg et al.](https://arxiv.org/abs/astro-ph/0603327) discuss the importance of the viewing direction for Vega. The radius factors used here are sensitivity assumptions. They are not a fit to a rotating star.

The [mean and errors](summary.csv) and [combined baseline weights](weights.csv) suffice for an offline analysis. For each measured squared visibility $y_i$ in fractional units, set $v_i=\sqrt{y_i}$ and $s_i=\delta y_i/(2v_i)$. Normalize weights $w_i$ proportional to $1/s_i^2$. The mean is $\sum_i w_i v_i$. The independent error is $\sqrt{\sum_i(w_i s_i)^2}$. For perfect correlation within a night sum the weighted errors within that night before taking the quadrature sum across nights. For fully shared errors add all weighted errors directly.

A post-plan calculation keeps the same marginal errors and weights. For each calibrator HD number, accumulate its Table 1 coefficient times its squared-visibility error in percentage points, divided by $200v_i$. Treat this vector of loadings as a response to independent unit-variance diameter errors. For distinct observations add their loading dot product to the covariance matrix. Keep the published variances on the diagonal. This linearized estimate gives an amplitude error of 0.001573, versus 0.001492 for independent observations and 0.003717 for perfect within-night correlation. It cannot describe every atmospheric, extraction or model error.

## Physical model

All light is stationary, centrally symmetric and incoherent with the star. Each optically thin ring represents a distribution of spherical absorbers reradiating their incident power isotropically. There is no occultation, mutual heating, reflected light or energy exported from the system. The calculation ignores packing and stability. A feasible mixture need not be buildable. The radius follows from the ratio of a sphere’s projected to emitting area,

$$
r(T)=s\frac{\theta_\star}{4}\left(\frac{9550\,{\rm K}}{T}\right)^2 .
$$

Here $\theta_\star$ is the stellar angular diameter and $s=1$ in the baseline model. A scale change alters the equilibrium location while keeping the observer's stellar spectrum fixed. Use radians for interferometric phases. Let $K=2.12$ μm, $F$ be the total intrinsic circumstellar to stellar flux ratio at K, and $w(T)$ be the normalized distribution of that circumstellar flux. Angle brackets below average over $w(T)$, distinct from observation weights. Define

$$
R_\lambda(T)=\frac{B_\lambda(T)/B_\lambda(9550\,{\rm K})}{B_K(T)/B_K(9550\,{\rm K})}.
$$

An annulus has visibility $J_0(2\pi B r/K)$ at projected baseline $B$. A uniform disk has visibility $2J_1(x)/x$ for $x=\pi B\theta_\star/K$. Let $J$ and $V_\star$ be their means over the observed baselines. The Gaussian field coupling is $G=0.03^{(r/1\,{\rm arcsec})^2}$. In the monochromatic model the amplitude is

$$
V=\frac{V_\star+F\langle GJ\rangle}{1+F\langle G\rangle}.
$$

The model uses the positive branch in the first stellar lobe. The single-wavelength shifts recalculate stellar and ring visibilities with the appropriate contrast relative to K. The band proxy uses 21 equally weighted wavelengths from 1.94 to 2.34 μm, averaging numerator and denominator separately after dividing each by its stellar flux. It is a sensitivity check and omits the actual FLUOR spectral weights and power estimator. The diameter changes of ±0.020 mas are chosen stresses. No attempt is made to reconstruct a joint diameter posterior.

The azimuth-averaged transmission of a destructive two-aperture null is $D=[1-J_0(2\pi B_{\rm null}r/\lambda)]/2$ at 10.6 μm. Thus the null and 12 μm excess are

$$
N=\frac{F\langle R_{10.6}D\rangle}{1+F\langle R_{10.6}(1-D)\rangle},\qquad P=F\langle R_{12}\rangle .
$$

## Bounding any mixture

Let $h,n,p$ denote upper allowed amplitude, null and 12 μm excess. For example, in the primary calculation $h=0.9190092$, $n=0.016$ and $p=0.112$. Since both infrared observables increase with $F$, set the K amplitude to its highest allowed value. With $d=V_\star-h$ and $L=G(h-J)$ this gives $F=d/\langle L\rangle$. Substitution leaves two linear constraints

$$
\langle A\rangle=\langle dR_{10.6}[(1+n)D-n]-nL\rangle\le0,\qquad
\langle C\rangle=\langle dR_{12}-pL\rangle\le0 .
$$

[solve.py](solve.py) maximizes the share with $T\le T_c$ on a 0.25 K grid. Each [explicit mixture](witnesses.csv) gives a feasible lower bound on that maximum. For any nonnegative multipliers $a,b$ the maximum is at most

$$
\sup_{800\le T\le2400}\left[\mathbf1_{T\le T_c}-aA(T)-bC(T)\right].
$$

The [saved multipliers](limits.csv) come from the grid dual. To bound the supremum independently of grid sampling, split the domain into intervals of 0.025 K. Enclose radius, field coupling and each monotone Planck color by their endpoint values. The color is monotone because $x/(1-\exp(-x))$ increases for positive $x$. Evaluate $J_0$ at the middle phase and allow its value to change by up to half the phase span, using $|J_0'|\le1$ from its angular integral. These give an upper bound on $L$ and lower bounds on $A,C$, with the sign of the null coefficient accounted for. Count any interval touching the cool range as cool for this upper bound. All 20 gaps are below 0.11 percentage points. Computations use floating point without outward rounding. [check.py](check.py) reconstructs each solution by integrating around the rings and across the stellar disk without using Bessel functions or the optimization code.

## Synthetic trials and additional diagnostics

[diagnostics.py](diagnostics.py) simulates rings at 1,000 and 1,882.75 K with cool shares 0, 0.5 and 1. Each mixture is scaled to the observed mean amplitude. Independent Gaussian noise is added to that amplitude and the predicted photometry. For each mixture we reuse the same 10,000 pairs of standardized deviates across four error treatments. These paired trials cannot be pooled as independent experiments.

With the null omitted, the smallest possible average $C$ under a half-cool requirement is half the minimum over cool temperatures plus half the overall minimum. This follows by allocating half the mass to a required cool component and the rest freely. We reject only if the relaxed minimum is positive, using conservative 1 K intervals. If the star alone passes the K threshold we give no veto. A negative photometric cap where excess is required is infeasible. See [all counts](trials.csv). These are conditional sensitivity diagnostics with a fixed stellar model.

The [minimum signals](half.csv), [baseline search](forecast.csv) and [continuous radius variation](spread.csv) extend the original plan. For a trial null threshold $q$, minimize the expected numerator minus $q$ times the expected denominator after eliminating $F$. Again half the flux is restricted to cool temperatures and half is free. Find the zero by bisection or iterating the ratio at the minimizing pair. The two columns in the forecast tables bracket the minimum with a lower bound and a feasible example. Different observables can have different minimizing rings.

The first forecast checks 17 projected baselines using three common radius factors (0.75, 1 and 1.10), with 0.1 K intervals. In each of the three error models, 20 m maximizes the smallest floor across those factors among the baselines tested. The second calculation lets every ring choose its own radius factor over the entire range, checking six baselines. It subdivides temperature and scale into cells. Use the smallest possible numerator and largest possible denominator per cell for a conservative lower bound, and actual corner values for a feasible example. The finer 1 K by 0.0025 grid tightens all 18 brackets from the coarser grid. This is an idealized design comparison. It does not establish a global optimum in baseline or account for signal-to-noise changes.

## Reproduction

Run in the study directory with Python 3.12.16 and the [pinned packages](requirements.txt) in an isolated environment. The optional source step needs internet access and Poppler's `pdftotext` (tested with 25.03.0). Skip the three lines from `extract.py` through the comparison of `weights.csv` for offline use. The numerical scripts read the archived summary and weights.

```bash
set -e
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir replay
cd replay
python3 -B ../extract.py
cmp summary.csv ../summary.csv
cmp weights.csv ../weights.csv
for step in solve check diagnostics forecast spread figure
do
    python3 -B "../$step.py"
done
for file in limits.csv witnesses.csv trials.csv half.csv forecast.csv spread.csv vega.svg
do
    cmp "$file" "../$file"
done
```

A separate download and clean rerun reproduced all eight CSV files and the SVG byte for byte. Solver versions or math libraries can change the final digits or select different mixtures with the same objective. The [plan timestamp](plan.time) and [checksum](plan.sha256) document the local workflow only.
