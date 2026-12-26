# What if all the alloy fragments have to share one age distribution?

Moussa El Najmi (@moussan) · 26 December 2026 · Exploratory mathematical supplement. OpenAI Codex (GPT-6) assisted with derivation, coding, numerical checks and writing. This calculation revisits only the [37 pilot abundance records](../audit_results.csv) from the [iron budget study](../Research-Note.md). No reserved abundance was analyzed.

## The constraint

The two metals can sink in opposite directions relative to iron. Treating the chromium and nickel inventories separately can implicitly choose an old pulse for one metal and a fresh pulse for the other. A fixed alloy supplies them together.

For element X use the original number ratio r_X of the 74/18/8 Fe/Cr/Ni mass recipe and the expanded observed upper ratio R_X. Use a common reservoir with time-independent, positive exponential lifetimes. Write u for elapsed time in Fe lifetimes, b_X = τ_Fe/τ_X − 1 and a_X = ln(R_X/r_X). Let f be the fraction of the **currently visible** Fe from this recipe. Give each packet probability proportional to its surviving Fe. For f > 0, nonnegative other inventories require

$$
f \, \mathbb{E}[e^{-b_X u}] \le e^{a_X}.
$$

By convexity, replacing the distribution by a single packet at its mean age can only reduce each required companion abundance. Therefore the sharp log ceiling with ages from zero through T is

$$
\max_{0\le t\le T}\min\{0,\ a_{Cr}+b_{Cr}t,\ a_{Ni}+b_{Ni}t\}.
$$

Omit unavailable terms. To see sharpness, use one packet at an optimizing age and supply remaining Fe and companions from unrestricted nonnegative inventories. The same low Fe value is used for both expanded ratios. No joint abundance prior or cap on original packet mass is imposed. Extra geological restrictions could reduce the ceiling.

The minimum of finitely many lines is piecewise linear. Evaluate zero, the finite endpoint if present and all allowed line intersections including with zero. For unbounded ages, a falling line forces any feasible positive-f distribution to have finite mean since its exponential moment must be finite. If all slopes are nonnegative, a sufficiently old finite packet reaches the ceiling fixed by constant terms. No fit to data or age prior is needed. The calculation optimizes a composition budget. It does not date an observed event.

## Numerical check

Of 37 pilot objects, 21 have usable sinking times for Fe and at least one companion. Counts with expanded upper fraction strictly below 0.5 follow.

| Maximum age in Fe lifetimes | Separate bounds | Shared age distribution |
|---|---:|---:|
| 1 | 12 | 12 |
| 2 | 12 | 12 |
| 5 | 12 | 12 |
| 25 | 8 | 10 |
| Unrestricted | 6 | 8 |

The unrestricted ceilings change from 1 to 0.36986 for GD 362 and to 0.49420 for SDSS J073842.56+183509.06. The latter is only about 0.0051 dex below the decision boundary in a common upward shift. The maximizing ages are about 14.04 and 21.89 Fe lifetimes. These solutions would require exponentially large initial masses. They are limiting constructions. Models with multiple compositions, changing convection, uncertain diffusion or different transport can change the answer. The fresh 25/37 and one-lifetime 12/21 results remain unchanged. No evidence for manufacture follows.

## Reproduction

Run `python age.py` from this directory with Python 3.12. The script checks the archived pilot file digest and object split, recalculates all fresh ceilings, verifies the earlier one-lifetime result per object and writes [ceilings.csv](ceilings.csv). The earliest optimizing age is in Fe lifetimes. The two repeated runs produced SHA-256 `0641e1c4583f8105feeed007d5dde254c4835bd057f1cbee39e93bc08825f97a` on Linux. See [input provenance](../partition.json), [Williams et al. (2024)](https://arxiv.org/abs/2409.16046), the [readiness analysis](../readiness/) and [Huang et al. (2026)](https://doi.org/10.3847/1538-4357/ae742c) for background and the distinction from statistical classification.
