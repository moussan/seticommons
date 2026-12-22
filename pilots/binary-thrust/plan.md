# Pilot design

Recorded after reading the papers and before computing outcomes. This local record documents the analysis order. It has no external time certification.

* Test the design claim that fixed, sustained differential acceleration of 3 × 10⁻¹¹ m/s² can carry Alpha Centauri AB while confining Proxima for at least half of all directions. Uniform solid angle is a design measure. An operator could choose a direction deliberately.
* Primary snapshot from Kervella et al. (2017), Table B.1 differential Cartesian components and Eq. 2 mass. Check against an approximate orbit reconstructed from Akeson et al. (2021), Tables 8 and 10. The fits share data. Leave other wide systems and future astrometry untouched.
* Use the exact constant-force two-body escape test via the forbidden interval of the separated cubic, with a direct root check. Include the no-thrust case, 10⁻¹³ through 10⁻⁹ m/s², analytic guarantees and the half-confinement threshold. Use eight scrambled Sobol spheres of 65,536 directions. Show the range over scrambles.
* At the target use 2,048 Gaussian perturbations of the 2017 vector and mass with independent quoted component scales and 4,096 common directions. Repeat with doubled scales. Report orientation fractions and confusion relative to the nominal geometry. These are stress tests, without a joint covariance. Check shortcuts based on gravity and the energy saddle against the exact model.
* Integrate Cartesian trajectories for 64 directions at 1, 3 and 10 × 10⁻¹¹ m/s² for up to one million years. Stop at 200 au or when outward motion beyond the axial saddle proves escape under continued forcing. Count censored cases separately. Never infer a finite-time escape from the cubic alone.
* If the two central fits disagree about half confinement, report a fit-dependent result. If measurement stress spans half, do not claim a robust exclusion. No test here identifies artificial acceleration.
