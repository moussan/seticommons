# From disk brightness to minimum power

[Study and results](README.md) · [Input data](inputs.csv) · [Plan](plan.md)

## Observations and prior work

The numerical source is [Gillon et al., arXiv 2509.02128v1](https://arxiv.org/html/2509.02128v1) with the [journal article here](https://doi.org/10.1038/s41550-026-02806-9). This is a reanalysis of published summary measurements from JWST/MIRI F1500W phase curves and occultations. We did no new reduction of detector data.

| Source in the versioned manuscript | Input used |
| --- | --- |
| Table 1, dayside brightness temperature | Fit 1 allows atmospheric redistribution on both worlds. Fit 2 uses airless phase laws on both. Fit 3 uses an airless law on b only. |
| Extended Data Table 1 | Stellar temperature prior 2,566 ± 26 K |
| Extended Data Table 4, first results column | Scaled orbital radii 20.81 ± 0.12 and 28.44 ± 0.17 from a separate reduction by TJB |
| Calibrated stellar flux discussion | Adopted effective wavelength 14.87 μm |

We combine these point estimates without a joint covariance matrix. The scaled radii are held common across the three phase fits. The text describing the combined analysis identifies programs 1177, 2304 and 3077. The Table 1 caption in v1 says 2305 where the methods identify 2304. We follow the methods. The [input checker](source_check.py) reads the six temperatures and corresponding errors, geometry and stellar prior from the specified HTML cells.

For context, see [thermal constraints on GJ 1252 b](https://doi.org/10.3847/2041-8213/ac886b), [Lin and Daylan on rocky-planet thermal anomalies](https://doi.org/10.3847/1538-4357/ae580f) and the [nominal solar irradiance](https://www.astronomy.ohio-state.edu/pogge.1/Ast2292/Docs/NominalConstants.pdf) of 1,361 W/m². The new calculation asks whether an engineered reduction in the energy supply can be compatible with a fixed disk brightness even when the surface temperature distribution is unknown.

## The energy inequality

Write $T_{\rm irr}=T_\star/\sqrt{a/R_\star}$ and $P_0=\pi R_p^2\sigma T_{\rm irr}^4$. A shade diverting a fraction $s$ leaves at most $(1-s)P_0$ to be reradiated. We use a circular orbit, a steady energy budget, an unobscured view of a spherical planet at full phase and isotropic local specific intensity. The visible surface may have any temperature map. No internal heating, delayed release of stored heat, extra emitting area, light from the shade or other source of eclipse flux enters this budget.

Set $T_0=400$ K for scaling, $p(T)=B_\lambda(T)/B_\lambda(T_0)$ and $e(T)=(T/T_0)^4$. Let $\mu$ be the cosine of the angle to the observer and brackets denote averages around a ring of fixed $\mu$. The normalized brightness $F$ and emitting cost $E$ obey

$$
F=p(T_b)=2\int_0^1\mu\langle p(T)\rangle\,d\mu,\qquad
E=2\int_0^1\langle e(T)\rangle\,d\mu.
$$

The observed light uses projected area while the energy uses actual area. Thus $r=E(T_0/T_{\rm irr})^4$ is the share of unshaded input required by the visible hemisphere. For every possible map $s\leq 1-r$. Giving the invisible side zero cost and allowing arbitrary heat concentration weakens the exclusion. Gray dilution is allowed through mixtures with dark patches. An optimum can be physically difficult to realize. For example, the nominal b solution peaks at 586 K versus an irradiation temperature of 562.5 K. Assuming a uniform dayside at 490 K would instead require 115% of the entire power budget.

For any positive multiplier $L$, define $g(u)=\sup_{T\geq 0}\{u p(T)-e(T)\}$. At every patch $e\geq L\mu p-g(L\mu)$. Integrating gives the lower bound

$$
E \geq L F-2\int_0^1 g(L\mu)\,d\mu.
$$

[limits.py](limits.py) constructs the upper envelope of lines in $u$. Once the active intervals are known both integrals are elementary. Bisection matches the required brightness. The same envelope gives an upper bound on light at a fixed cost, used for the half-power threshold. The reported brightness factor divides the observation by that upper bound.

- For a lower cost bound, credit each temperature bin with the light from its hot end at the energy cost of its cool end. Both light and cost increase with temperature, so this relaxes the inequality in the safe direction.
- For a feasible cost, use actual grid temperatures and choose the maximizing line at each viewing angle. A slight excess of light can be removed by mixing with zero emission.
- The grid ends at 4,000 K. The Rayleigh–Jeans inequality gives $p(T)\leq C(T/T_0)$ with $C$ computed from the spectral weights. The code checks $LC<10^3$, so the tail above the grid cannot improve on darkness.
- The [0.25 K](coarse.csv) and [0.0625 K](limits.csv) grids give nested bounds. All 36 fine-grid brackets are narrower than 0.044 percentage points of total power. No tested decision threshold cuts a bracket. These are floating-point checks, without directed rounding.

In the results, `min_power_fraction` and `feasible_fraction` bracket the minimum. `shade_ceiling` is one minus the lower bound, slightly more permissive than the continuous optimum. `dual_L` is the multiplier for the relaxed grid. `stress` counts adverse shifts. `earth_excluded` compares minimum power per planetary cross section directly with 1,361 W/m².

### Independent monochromatic calculation

[continuous.py](continuous.py) solves the stationarity equation without a temperature grid. In units where $x=hc/(\lambda kT)$, the intensity is $I=1/(\exp x-1)$ and the cost is $x^{-4}$. The marginal cost is

$$
u(x)=\frac{d(x^{-4})}{dI}=\frac{16\sinh^2(x/2)}{x^5}.
$$

The positive branch ends where a tangent passes through zero, at the positive root of $x_0=4(1-\exp(-x_0))$. For a central value $x_c$, solve $u(x)=\mu u(x_c)$ up to $x_0$, then set the rest of the disk dark. Quadrature in $x$ and a scalar root search match $T_b$. All [18 solutions](continuous.csv) fall inside the numerical brackets to output precision. The plot uses these smooth solutions.

## Response and spectrum checks

The filter calculation substitutes the photon integral $\int R(\lambda)\lambda B_\lambda(T)d\lambda$ for monochromatic radiance and normalizes it in the same way. It treats the published brightness temperature as a band-equivalent temperature. This proxy checks response sensitivity only. The service profile excludes nominal telescope optical transmission. All 18 decisions for each of the three diversion targets agree between spectral treatments.

An additional [response-only calculation](selective.py) drops the blackbody spectrum. For nonnegative Lambertian radiance, each joule contributes at most the peak tabulated $\lambda R(\lambda)$ in photon-weighted units, with projection at most unity. The band-equivalent signal therefore requires at least

$$
\frac{\pi\int \lambda R(\lambda) B_\lambda(T_b)\,d\lambda}{\max_\lambda(\lambda R(\lambda))}
$$

watts per square metre of cross section under this discrete response model. This weak bound requires only [4.16% of input for b and 3.78% for c](selective.csv). It is a necessary condition. It need not be attainable.

### Explicit selective surfaces

The [post-plan examples](surface.py) use a point source with a blackbody stellar spectrum. Write $A(T)$ for Planck-mean absorptivity, equal to the corresponding emissivity. The spectral value is unity below 4 μm and from 12 to 18 μm, and a constant $\eta$ elsewhere. For incident fraction $f=1-s$, solve

$$
T^4 A(T) = f\mu T_{\rm irr}^4 A(T_\star)
$$

on every visible ring. Fit $\eta$ to the disk brightness at 14.87 μm. Repeat with $\eta=1$ and adjust $f$ to define the matched black reference. At 10 μm integrate the emitted intensity and add the full-phase Lambert reflection $(2/3)(1-\eta) f (R_\star/a)^2 B_\lambda(T_\star)$. This assumes neutral shading and unobstructed outgoing radiation. No atmospheric transfer, finite stellar disk, realistic mineral composition or heat transport is modeled. The fit tests one dayside datum per planet, leaving phase shape and other wavelengths unconstrained.

Using 48 and 96 quadrature nodes changed the tabulated dimensionless results by under $10^{-6}$. [verify.py](verify.py) independently sums the exponential series for the Planck integrals, finds local temperatures with a scalar solver and integrates over the disk by adaptive quadrature. It checks all six fits and their second-colour predictions.

## Synthetic tests

[controls.py](controls.py) uses $T=T_{\rm irr}(h\mu)^{1/4}$ with absorbed fraction $h$ of 1, 0.75, 0.5 or 0.25. A wavelength-separated heating law gives $h=(1-s)(1-A_B)$ for Bond albedo $A_B$. Temperature alone cannot separate these factors. For threshold $t$ and Gaussian temperature noise of scale $\sigma_T$, the chance that the measured temperature minus $k\sigma_T$ exceeds $t$ is $\Phi((T_{\rm true}-t)/\sigma_T-k)$. The specific noise exercise is an additional diagnostic. It ignores retrieval covariance, calibration bias and stellar variability.

## Reproduce

Run from this directory using Python 3.12.16 and the pinned [dependencies](requirements.txt) in an isolated environment. The results and figure are written in the working directory. Keep the checked-in copies separate.

```bash
set -e
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
mkdir reproduction
cd reproduction
for step in source_check limits continuous controls selective surface plot verify
do
    python3 -B "../$step.py"
done
for file in coarse.csv limits.csv continuous.csv controls.csv noise.csv selective.csv surface.csv shade.svg
do
    cmp "$file" "../$file"
done
```

The HTML check and filter download need internet access. The filter reader checks the SHA-256 of the 817 wavelength and throughput pairs after fixed decimal normalization. No filter table, paper, proprietary material or detector file is bundled. Only the cited factual inputs and our own code, derived tables, figure and text are included. A local timestamp and checksum accompany the plan. They do not establish an independent registration date.

For an offline check run `python3 -B verify.py` here. For an offline recomputation in a fresh subdirectory run `python3 -B ../limits.py --mono-only` followed by the continuous, controls, surface and plot scripts. The full verifier expects the full set of CSVs. Library or platform changes may affect last digits.

**Filter credits.** This research has made use of the [SVO Filter Profile Service “Carlos Rodrigo”](https://svo2.cab.inta-csic.es/theory/fps/), funded by MCIN/AEI/10.13039/501100011033/ through grant PID2023-146210NB-I00. We used the [JWST/MIRI.F1500W profile](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=JWST/MIRI.F1500W) referencing [STScI](https://jwst-docs.stsci.edu/display/JTI/MIRI+Filters+and+Dispersers). See [Rodrigo et al. 2024](https://ui.adsabs.harvard.edu/abs/2024A%26A...689A..93R/abstract), [Rodrigo, Solano and Bayo 2012](https://ui.adsabs.harvard.edu/abs/2012ivoa.rept.1015R/abstract) and [Rodrigo and Solano 2020](https://ui.adsabs.harvard.edu/abs/2020sea..confE.182R/abstract).
