# Mars oxygen: conservation and co-product screen (checkpoint)

Independent study directed by Moussa El Najmi (@moussan), GPT-6-assisted hypothesis development, source retrieval, coding, numerical checks, and manuscript drafting. No SETI desk ID, submission, PR, peer review or detection. **Exploratory summary-data analysis; not a validated individual-observation result.** This is a checkpoint, not another completed pilot.

## Question and restricted model (specified after reading published summaries)

Can a seasonal positive-only CO2-to-O2 source with ordinary slow atmospheric oxygen destruction explain *both* the rising and falling O2/Ar ratio, and what would a co-located, vented, retained CO co-product require? Oxygen production by solid oxide electrolysis is a real terrestrial technology demonstrated by MOXIE (Hoffman et al. 2022, DOI 10.1126/sciadv.abp8636). There is no evidence that an analogous source operated on Mars before the rover. Natural CO2 photolysis has the same net stoichiometry. The oxygen signal alone cannot discriminate.

The exploratory restricted model is a single tracer-normalized, well-mixed reservoir with nonnegative production and first-order loss lifetime at least 10 Earth years, no changing air-mass mixing, and inert Ar. This excludes rapid natural sinks and transport by construction. A vented CO source adds two CO molecules per O2 molecule; a retention parameter 0–1 permits storage, chemistry or exchange, so the retained co-product is not inevitable.

## Provenance, limitations and plan

Trainer et al. 2019, *Seasonal Variations in Atmospheric Composition as Measured in Gale Crater, Mars*, https://doi.org/10.1029/2019JE006175, section 4.2.1 and Tables 1, 3, online corrected version. The analysis uses only reported rounded seasonal summaries and selected measured pressures from the public paper, no reproduction of tables. The authors already reported seasonal oxygen variation corrected using argon, and discussed photochemical loss and soil reservoirs. Our extension is a finite-window source/sink and vented-co-product sensitivity budget, not discovery of the oxygen variation or proof of global novelty.

The underlying dataset is Trainer 2019, https://doi.org/10.7910/DVN/CVUOWW (CC0, confirmed by https://datasetcatalog.nlm.nih.gov/dataset?q=0000043144). On 22 Dec 2026 Harvard Dataverse redirected to its [service outage notice](https://support.dataverse.harvard.edu/status); publisher spreadsheet download also unavailable here. No individual mixing ratio table was retrieved. No later year's individual data opened. Holdout plan: once archive access returns, inspect MY31–32 individual O2, Ar, N2, CO and timing/pressure metadata; reserve MY33–34 individual points from the formal training fit, acknowledging that the MY33 published summaries have already been seen and are **not blind**. For a genuinely blind external confirmation use later, independent measurements released after the 2019 paper, if available. CO is unavailable in the paper after mission sol 830; simultaneous CO for the MY33 events cannot be inferred. Do not treat the first 830 sols' pressure-corrected CO mean as a contemporaneous observation or its reported uncertainty as a single measurement sigma.

The mass calculation assumes an isothermal hydrostatic column and a uniform excess up to a specified height, using measured local pressure and the annual molar mass as an approximation. It does not demonstrate that the enhancement fills any such layer or region. The flux is an equivalent *net* column change divided by elapsed time, not a measured surface production flux; exchange, sinks and circulation can dominate it. Standard-state Gibbs scale (298 K; not a thermodynamic bound at Martian partial pressures) and NASA's stated MOXIE design point (260 W and 6 g/h, https://science.nasa.gov/resource/could-nasas-moxie-help-astronauts-breathe-on-mars/) illustrate order-of-magnitude power only. MOXIE actually emits CO: https://www.nasa.gov/news-release/nasas-perseverance-mars-rover-extracts-first-oxygen-from-red-planet/. Energy supply does not distinguish origin. No extrapolation to the whole planet.

## Preliminary results (published summaries, no individual-fit significance)

| Evidence or calculation | Result | Meaning |
|---|---:|---|
| MY33 O2 at solar longitude about 60° to 141° | ≈1,700 to 2,200 ppm | Previously published measurement, not a new discovery |
| End value expected at constant O2/Ar | ≈1,830 ppm | Argon-normalized difference ≈370 ppm, 20.2% above expectation |
| Rise interval | 173.72 sols | Table 1 first ingestion times |
| MY33 decrease in O2/Ar over 39 Earth days | ≈23% | Published observation; slow loss alone (10-year lifetime) permits only 1.06% decrease |
| Excess decline beyond slow-loss-only boundary | ≈21.94 percentage points of starting ratio | Additional sink or exchange required **at central values** if one-reservoir model is valid; effective decay time ≈149 days |
| MY31 fall over ~201 sols | ≈20% | Nominal 10-year loss permits 5.50%; central additional decline ≈14.50 percentage points |
| Equivalent O2 column at 705 Pa and uniform excess through atmosphere | 0.05174 kg/m² | Equivalent net accumulation at 3.35 µg/m²/s |
| Illustrative 1 km layer | 9% of full column | Vertical extent not measured |
| Full-column standard-state chemical energy rate | 0.0539 W/m² | Scale only, not exact Mars free energy |
| Full-column linear MOXIE design scaling | 0.523 W/m² | Engineering comparison, not measured technology |
| CO equivalent excess if both gases are retained equally | 740 ppm | Required co-product under paired stoichiometry; contemporaneous CO unmeasured here |

Unit check: the full-column accumulation rate is 3.35 × 10⁻⁹ **kg** m⁻² s⁻¹ = 3.35 µg m⁻² s⁻¹. The column fraction at 1 km uses a 10.82 km illustrative isothermal scale height. Under a 100 W/m² assumed power supply the MOXIE design scaling represents 0.523% collector-to-affected-area ratio; this assumes 100 W/m² delivered electrical power per collector area, not measured incident surface sunlight. Scale-up, efficiency and transport are not established.

The source/sink test is **not a measured rejection**. At the paper's typical 18% O2 and 2% Ar relative errors approximated as independent log-sigma values, the nominal one-sided 5% test has only 25.3% conditional power against a 23% fall (simulation 25.327%, false flag 5.011%). At 0.9 assumed temporal correlation the same simulation gives 92.7% power (false flag 5.045%); a negative differential log bias of 0.05 raises the nominal null false-flag rate to 15.2% in that scenario. Exact row-level covariance is needed. For 90% power at nominal 5% false flags, the *difference* of log O2/Ar needs standard error no greater than 0.0857 in the zero-bias Gaussian model.

For retained CO, normalize both differences to endpoint Ar. The atomic balance is two molecules of CO per molecule of O2, for 2CO2 → 2CO + O2. Equal transport and no selective sink predict 740 ppm equivalent CO excess. If only 10% is retained relative to oxygen, the prediction is 74 ppm. With a hypothetical 100 ppm uncertainty on the Ar-referenced CO difference, conditional detection power is nearly 100% vs 18.3% respectively (simulation 100% and 18.20%). To reach 90% detection power at a one-sided 5% false flag threshold requires difference sigma ≤253 ppm at full relative retention or ≤25.3 ppm at 10%. No observational CO exclusion can be claimed without simultaneous CO and validated calibration; neither a positive nor a negative correlation is uniquely technological.

## Reproduction

Run `python analyze.py` (Python 3, NumPy); all outputs are deterministic CSV. The sensitivity calculations use Gaussian log-ratio errors as scenarios: the individual point uncertainty and temporal correlations are not available, so none is an observational significance. Stress tests include independent and correlated errors, relative biases and different assumed lifetimes. Monte Carlo tests use 200,000 trials per condition. A new independent seasonal data study with concurrent O2/Ar, CO/Ar, N2/Ar, pressure and transport constraints is needed before any formal submission.
