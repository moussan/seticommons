"""Solid-angle calculation, simplified-screen errors, and measurement stress."""
import numpy as np
from orbit import K, ERR, AU, TARGET, classify, models, params, save, snapshot, sphere


def scan():
    strengths = np.unique(np.round(np.r_[0., np.arange(1, 81), .01, .1, 100, 1000]*1e-12, 22))
    limits, rows, trials = [], [], []
    for name, state in models():
        r, vc, h, k = state
        g, e0 = params(state)
        all_safe = g*(np.sqrt(1-e0)-1)**2
        none_safe = -g*e0
        samples, medians = [], []
        for seed in range(135, 143):
            dirs = sphere(16, seed)
            fractions = []
            for a in strengths:
                bound, closed = classify(state, dirs, a)
                # Positive = predicts future escape. Every rate here is
                # expressed as a fraction of the entire sphere.
                fractions.append([bound.mean(), (bound & ~closed).mean(),
                                  bound.mean() if a >= g else 0.,
                                  (~bound).mean() if a < g else 0.])
            assert np.all(np.diff(np.array(fractions)[:, 0]) <= 0)
            samples.append(fractions)
            lo, hi = all_safe, none_safe
            for _ in range(25):
                mid = (lo + hi)/2
                if classify(state, dirs, mid)[0].mean() >= .5:
                    lo = mid
                else:
                    hi = mid
            medians.append((lo + hi)/2)
            trials.append([name, seed, classify(state, dirs, TARGET)[0].mean(), medians[-1]])
        for a, trial in zip(strengths, np.transpose(samples, (1,0,2))):
            rows.append([name, a, trial[:,0].mean(), min(trial[:,0]), max(trial[:,0]),
                         *trial[:,1:].mean(axis=0)])
        limits.append([name, r/AU, h*vc, k*vc, np.hypot(h,k)*vc, np.sqrt(2)*vc,
                       g, all_safe, np.mean(medians), min(medians), max(medians),
                       none_safe, np.mean(medians)/g])
    save('limits', 'fit R_au radial_m_s transverse_m_s speed_m_s escape_m_s g_m_s2 '
         'guaranteed_below_m_s2 half_m_s2 half_min half_max escape_above_m_s2 half_over_g', limits)
    save('scan', 'fit acceleration_m_s2 confined low high saddle_false_escape '
         'gravity_false_escape gravity_missed_escape', rows)
    save('scrambles', 'fit seed confined_at_target half_m_s2', trials)


def stress():
    # Hold the directions fixed in the physical Galactic frame, using the
    # unperturbed radial, transverse and normal directions as reference.
    dirs = sphere(12, 73)
    def frame(data):
        pos, vel = data[:3], data[3:6]
        def unit(x):
            return x / np.linalg.norm(x, axis=0)
        i = unit(pos)
        j3 = unit(np.cross(pos, vel, axis=0))
        return np.array([i, np.cross(j3, i, axis=0), j3])
    sky = frame(K).T @ np.array(dirs)
    central = classify(snapshot(K), dirs, TARGET)[0]
    z = np.random.default_rng(1107).standard_normal((2048,7))
    rows = []
    for scale in (1, 2):
        results = []
        for noise in np.array_split(z, 32):
            values = K[:,None] + scale*ERR[:,None]*noise.T
            state = tuple(x[:,None] for x in snapshot(values))
            local = np.einsum('ijk,jl->ikl', frame(values), sky)
            assert np.allclose(np.sum(local**2,axis=0), 1)
            bound = classify(state, local, TARGET)[0]
            results.extend(zip(bound.mean(axis=1), (~bound[:,central]).mean(axis=1),
                               (~bound[:,~central]).mean(axis=1), (params(state)[1][:,0] >= 0)))
        frac, fp, tp, already = np.array(results).T
        rows.append([scale, len(z), len(central), central.mean(), *np.quantile(frac,[.05,.5,.95]),
                     (frac>=.5).mean(), fp.mean(), tp.mean(), already.sum()])
    save('stress','scale draws directions reference_confined q05 median q95 '
         'share_at_least_half false_escape_rate escape_recovery initially_unbound_count', rows)


if __name__ == '__main__':
    scan()
    stress()
