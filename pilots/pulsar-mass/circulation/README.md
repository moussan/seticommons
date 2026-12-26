# What must move inside a rotating Vela beacon?

**Moussa El Najmi · 26 December 2026 · Independent gravitational physics follow-up**

[The original mass test](../) left one possibility open. At twice Vela’s corotation radius, a sufficiently large structure could meet both gravitational-wave limits without using all of its example mass budget. Can its angular momentum stay aligned with the spin axis?

**Rigid rotation alone fails under the assumptions below.** For a self-balancing mass distribution of 0.10 Earth masses confined within 669.94 km, radiating 1% of spin-down power, the root-mean-square speed of the matter relative to the rotating pattern must be **at least 0.05088 c** (about 15,250 km/s). A circulation model balances the angular momentum at **0.06143 c**. This brackets a *kinematic* minimum. No solution for forces, stability or energy supply has been demonstrated. No gravitational-wave detection or evidence for technology is claimed.

## Assumptions and data

- The structure has a fixed density and stationary internal mass current in the frame rotating at the stellar angular speed. It is closed to mass exchange, has a fixed centre of mass and carries its own transverse angular momentum balance. There is no other reservoir and no external torque maintaining a rotating transverse angular momentum. Work to leading order over one rotation, neglecting secular spin evolution.
- Use a classical positive mass distribution and the leading slow-motion mass quadrupole formula. The star itself is taken as an axisymmetric, aligned background. No coherent cancellation by an unrelated emitter, significant additional field momentum, recoil or precession is included. The velocity bound concerns relative motion of material, not propagation speed of waves.
- The [O4a measurement, Table 2](https://arxiv.org/pdf/2501.01495#page=25) for J0835−4510 gives 11.19 Hz, 0.28 kpc, spin-down strain 3.41 × 10⁻²⁴ and dual-harmonic Bayesian limits 2.9 × 10⁻²⁴ at spin and 4.1 × 10⁻²⁶ at twice spin. These are **two marginal 95% limits**, used as a rectangular screening region. The speed floor has no assigned 95% credibility. We use the same fiducial stellar inertia of 10³⁸ kg m² and a 1.4 solar-mass star.
- [Jones (2010)](https://arxiv.org/abs/0909.4035) already explains how a pinned superfluid can balance a non-principal axis in a star. [Pitkin et al. (2015)](https://doi.org/10.1093/mnras/stv1931) study dual-harmonic searches. We ask about a bounded external distribution and the speed of its own internal flow. The calculation need not apply to a neutron star with a fluid reservoir. No priority claim is made.

## The bound and an example

The [derivation](PROOF.md) uses the time derivatives of the second moments in the rotating frame. A component of the mass distribution needed to radiate at the low frequency also tilts the angular momentum. A simple angular momentum argument gives 0.04104 c. Enforcing steady density raises this to 0.05088 c. Numerically minimizing a tighter relaxed bound gives 0.05268 c on a 101-point grid. The analytic figure is the quoted floor.

At 5% of wave power in the higher tone, a circulating ring carries 45% of the mass. Two fixed opposite points carry 52.66% and a balanced set of six points carries the remaining 2.34%. The ring material moves at 0.09158 c relative to the pattern. Its transverse angular momentum cancels the fixed pair’s. The two strains are 1.3295 × 10⁻²⁴ and 3.8125 × 10⁻²⁶. Both are below the reference limits.

Directly summing the mass and motion at 128 rotation phases verifies zero centre displacement, the two rotating moments, constant axial angular momentum and cancellation of transverse angular momentum to a relative residual below 10⁻¹². This is a check of prescribed trajectories. It is not an integration of the equations of motion.

## How the result can fail

| Case | Required internal RMS speed, lower bound |
| --- | ---: |
| O4a, nominal example | 5.09% of c |
| O4a with orientation information | 5.12% |
| [Earlier search, Table 4](https://arxiv.org/pdf/2111.13106#page=23) | 4.39% |
| Distance 10% larger | 5.05% |
| Half stellar inertia | 3.42% |
| Double the moving mass | 2.49% |
| Double stellar inertia | Mass already insufficient |

This weakens any proposed universal 5% exclusion. The example speeds reach 0.182 c in the inertial frame. Relativistic corrections, higher multipoles and stresses could matter at the precision of the narrow 5% comparison. Even the gravitational-wave constraints are model-dependent. The two observing epochs are separate checks and are not combined statistically.

A rigid structure alone would need an external transverse torque of at least 3.46 × 10³⁸ N m in this scenario. This is a rotating torque, not a spin-down power. The lower bound of 6.95 × 10³⁷ J on internal kinetic energy is likewise an energy scale, not a dissipation rate. A magnetic field, star or other compensator would change the angular momentum budget. A decisive next test would include the material and momentum of the supports in the same mass budget and solve force balance and stability.

## Reproduce

Run the following in this directory with Python 3.12 and its standard library.

~~~sh
python3 balance.py
python3 check.py
~~~

[Inputs and calculation](balance.py) · [Direct vector check](check.py) · [Model variations](budget.csv) · [Radius scan](radii.csv) · [Power splits](splits.csv) · [Example](example.csv)

The scripts embed only selected public numerical facts and physical constants. See [IAU nominal conversion constants](https://doi.org/10.3847/0004-6256/152/2/41) and the two LVK tables above. Blank results identify prior failures of the mass or amplitude constraint. This extension uses no reserved data and adds no new catalogue targets.

Moussa El Najmi directed the research. OpenAI Codex (GPT-6) assisted with the mathematical development, literature checks, software, validation and writing. Independent work, with no desk submission or peer review.
