"""Supplementary diagnostic after seeing the fit split. See METHODS.md."""
import numpy as np
from orbit import K, ERR, params, save, snapshot, models, classify, TARGET, sphere

rng = np.random.default_rng(1107)
z = rng.standard_normal((2048,7)).T
rows = []
for scale in (1,2):
    g, energy = params(snapshot(K[:,None] + scale * ERR[:,None] * z))
    high = -g*energy
    low = g*(np.sqrt(1-energy)-1)**2
    rows.append([scale,len(g), min(low), *np.quantile(high,[.05,.5,.95]), max(high),
                 (high<1e-10).sum(), (low>1e-12).sum()])
save('robustness', 'scale n min_low q05_high median_high q95_high max_high '
     'escape_guarantee_at_1e_minus10 trapped_guarantee_at_1e_minus12', rows)

# Isolate the effect of the local gravity scale from orbital phase and speed.
rows = []
for name, state in models():
    for source, speed in models():
        mixed = (*state[:2], *speed[2:])
        vals = [classify(mixed, sphere(16, seed), TARGET)[0].mean() for seed in range(135,143)]
        rows.append([name, source, np.mean(vals)])
save('mix','gravity_from normalized_velocity_from confined_at_target', rows)
