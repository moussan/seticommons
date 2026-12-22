# A photon budget for a deliberately illuminated cloud

## Scope and sources

[Lintott et al. (2009)](https://doi.org/10.1111/j.1365-2966.2009.15299.x) reported the ionization and luminosity of Hanny’s Voorwerp, discovered by Hanny van Arkel in Galaxy Zoo. They already used energy balance to infer the required luminosity of an active galactic nucleus. [Keel et al.](https://arxiv.org/abs/1206.3797) present Hubble evidence for an ionization echo from a fading nucleus. [Extended X-ray observations](https://arxiv.org/abs/1601.07550) also address that interpretation. The natural explanation motivates the time-dependent control.

Using helium recombination lines to constrain hard radiation is established practice. See, for example, [Woods and Gilfanov](https://academic.oup.com/mnras/article/432/2/1640/1030719) and [the NGC 1569 ionization budget](https://academic.oup.com/mnras/article/498/1/1496/5893796). I checked the literature on artificial illumination, ionization echoes and helium photon budgets and screened [100 recent SETI Commons records](https://seticommons.org/api/v1/contributions?limit=100) (IDs 46–145). This pilot tests a particular two-energy design against simultaneous energy and photon constraints, including escape and a residual echo. There is no priority claim.

The [local design](plan.md) follows inspection of the paper and atomic tables. Its [timestamp](plan.time) and [digest](plan.sha256) are local records only. The note describes a high interception efficiency. I chose 80% as a quantitative stress case, with 100% also reported. The four zones overlap the integrated measurement in coverage. They are separate bins of projected distance. They are not four replications.

## Input provenance

- [Lintott et al., arXiv 0906.5304v1](https://arxiv.org/abs/0906.5304v1) is the only observational input. [Table 2](https://arxiv.org/pdf/0906.5304v1#page=8) gives weighted energy flux ratios over a roughly 21 arcsecond slit segment from the William Herschel Telescope and Lick spectra. Use He II λ4686 and Hβ λ4861 from this same aperture. [Table 3](https://arxiv.org/pdf/0906.5304v1#page=7) gives four zone ratios without individual error bars. The inferred electron temperature is 13,500 ± 1,300 K from [page 6](https://arxiv.org/pdf/0906.5304v1#page=6). Following the authors we apply no additional internal extinction correction. Differential absorption or leakage can invalidate the assumed line conversion.
- The photoionization calculation uses [Storey and Hummer (1995)](https://academic.oup.com/mnras/article/272/1/41/967214) data distributed by [PyNeb, Luridiana, Morisset and Shaw](https://arxiv.org/abs/1410.6662). Use the [line emissivity files](https://github.com/Morisset/PyNeb_devel/tree/7aab5be7cf460e5e063a005253b1d60cffb63ecb/pyneb/atomic_data_fits) and [Case B total coefficients](https://github.com/Morisset/PyNeb_devel/tree/7aab5be7cf460e5e063a005253b1d60cffb63ecb/pyneb/atomic_data) at a fixed commit. Read the H I 4→2 and He II 4→3 columns. Match temperature nodes before dividing because the helium total table extends above the emissivity grid.
- [inputs.py](inputs.py) specifies filenames, URLs and digests. The [arXiv distribution license](https://arxiv.org/licenses/nonexclusive-distrib/1.0/) grants rights to arXiv. This repository redistributes no article, original figure, atomic table or PyNeb code. It contains an original analysis and derived results. Source files are obtained directly from their publishers or maintainers.

## Accounting in one aperture

In Case B, ionizing photons from recombination directly to the ground state are assumed to be absorbed locally. We count net recombinations to excited levels. Assume dilute gas, a steady ionization balance, predominantly recombination-powered hydrogen and helium lines, and no other source of the required helium ions in the primary test. Write $H$ and $Y$ for the net hydrogen and doubly ionized helium recombination rates. Let $\epsilon_i=j_i/\alpha_{B,i}$ be the energy in line $i$ per net recombination, using tabulated emissivity coefficients in erg cm³ s⁻¹ and total coefficients in cm³ s⁻¹.

Log-interpolate each coefficient in temperature. The observed density upper limit is below 50 cm⁻³. The lowest common tabulated density is 100 cm⁻³. Use that as a low-density proxy, with no extrapolation. The 1,000 cm⁻³ check tests sensitivity above the grid minimum and does not establish the error below it. The hydrogen and helium emitting volumes need not be identical, but the primary calculation assumes one temperature. A split-temperature case uses 20,000 K for hydrogen and 10,000 K for helium.

$$
R=\frac{L_{4686}}{L_{\mathrm{H}\beta}},\qquad
\frac{Y}{H}=R K,\qquad K=\frac{\epsilon_{\mathrm{H}\beta}}{\epsilon_{4686}}.
$$

At the reference temperature, $K=0.5191095$. The inferred photon yields are 0.11526 Hβ and 0.21405 He II λ4686 photons per respective net recombination. [Page 10 of Lintott et al.](https://arxiv.org/pdf/0906.5304v1#page=10) uses one Hβ photon per 12.2 recombinations in its estimate. The conversions differ. We retain the tabulated case as primary and explicitly substitute the lower 1/12.2 yield in a sensitivity check. Pairing that with helium at 10,000 K is a deliberately favorable combined stress scenario, not a second measured temperature.

### Necessary hard-photon condition

Let $S$ and $X$ be the soft and hard photon rates allocated to the measured gas. Assume the tested photon mixture applies locally. Filtering upstream, time variation or directing hard and soft beams at different apertures changes the test. A fraction $s$ of soft photons causes hydrogen ionizations. Each hard photon yields at most $u$ net ionizations of He⁺, with $u\le1$. The 100 eV photon cannot pay for two 54.4 eV ionizations. Exclude strong collisional ionization, line pumping, exotic particle sources and other ways to produce helium emission. Let $b$ denote the fraction of helium emission unrelated to the beam. We allow other sources of hydrogen emission since these only tighten the limit.

$$
s S\le H,\qquad (1-b)Y\le u X
\quad\Longrightarrow\quad
r=\frac{X}{S}\ge\frac{s(1-b)}{u}RK.
$$

This is deliberately favorable to the device. Hydrogen ionizations from the hard photons or from helium cascades reduce the allowance for $S$. At full soft efficiency, the estimated minimum is 20.76 hard photons per 100 soft. At $s=0.8$, $u=1$, $b=0$, the limit is 16.61. The maximum allowed $s$ at the design ratio is $0.1u/[(1-b)RK]$. The two ways to evade the bound in the report vary one parameter at a time. Passing the inequality would not demonstrate a self-consistent ionization structure.

### Separate partial energy check

For a pure steady source, assume each net hydrogen recombination ultimately releases at least 13.6 eV in escaping or reprocessed radiation distinct from the metal lines counted here. Assume no significant recycling of that cascade into those same metal lines. Sum the twelve unblended or grouped forbidden-line entries in Table 2 for oxygen, neon, nitrogen and sulfur, omitting the blend with hydrogen and omitting unlisted doublet members. The printed oxygen blend label is used only to locate its group flux. Their total relative to Hβ is 17.11. With line energies expressed in eV, require

$$
13.6+17.11\,\epsilon_{\mathrm{H}\beta}\le P/H\le (15+100r)/s.
$$

We do not count Hβ a second time or add the entire helium ionization potential, because helium cascades can ionize hydrogen. This is a partial lower budget with extra assumptions, using nominal metal fluxes without a confidence interval. The upper budget credits even photons that escape. The photon-count result does not depend on this energy estimate. [Optimization](optimization.csv) independently maximizes helium supply subject to these inequalities for 72 settings.

For scale only, applying the slit ratio to the paper's integrated Hβ luminosity of $1.4\times10^{41}$ erg s⁻¹ gives $H=2.97\times10^{53}$ s⁻¹ and $Y=6.17\times10^{52}$ s⁻¹. At the ten-per-hundred limit the minimum incident power to cover helium is $250\,\mathrm{eV}\times Y$, or $2.47\times10^{43}$ erg s⁻¹. The hydrogen budget at $s=0.8$ allows only $1.49\times10^{43}$ erg s⁻¹. This extrapolation assumes representative line ratios. It is not a measurement of the galaxy’s total luminosity. The slit-only test avoids the extrapolation.

## Errors and independent checks

[bounds.csv](bounds.csv) uses the reported scatter 0.02 on $R$ as a Gaussian standard deviation. The conditional one-sided 95% lower limit replaces $R$ by $R-1.64485(0.02)$. Systematics and selection of this known high-ionization object prevent a general confidence statement. [stress.csv](stress.csv) separates the atomic choices, hard and soft efficiencies, helium contamination and ratio offsets. Descriptive zone calculations use the same conversion throughout.

[check.py](check.py) repeats the calculation by converting energy ratios to photon counts and interpolating the yields directly. The results agree to better than $10^{-12}$. For simulated observations, set $s=0.8$, $u=1$, $b=0$ and saturate both photon constraints, giving $\mu=r/(0.8K)$. Draw $R_{\rm obs}=\mu(1+gZ_1)+0.02Z_2$ with independent standard normal deviates, seed 2497 and 200,000 draws reused per setting. Here $g$ is relative calibration scatter. The decision ignores $g$ to measure the effect of missing that uncertainty.

Reject a ten-per-hundred budget when $R_{\rm obs}>0.1/(0.8K_{\rm rule})+1.64485(0.02)$. The nominal and most permissive combined cutoffs are 0.27369 and 0.40194. Compare every simulated rate with its analytic normal tail. At the design boundary a rejection is a false exclusion. Above it the rate measures sensitivity for this constructed family. If the alternative hydrogen yield is true and the reference rule is used, false exclusions reach 99.94% even without calibration scatter. This is why [power.csv](power.csv) includes mismatched conversions. No rule here identifies technology.

## Fading source control

[echo.py](echo.py) holds electron density, temperature and Hβ fixed after the hard source changes. The excess He⁺⁺ population decays with $\tau=1/(n_e\alpha_{B,\mathrm{He}})$. For a final ratio $R_f=0.1/(0.8K)$,

$$
R(t)=R_f+(R_0-R_f)\exp(-t/\tau).
$$

[echo.csv](echo.csv) gives elapsed local times under illustrative initial ratios. A numerical integration checks every crossing. This calculation omits light-travel smearing, changes in gas temperature, density structure and motion of ionization fronts. It demonstrates a degeneracy in the steady inference. It does not reconstruct IC 2497’s history or supply evidence of a beam.
