"""Independent numerical verification of the pooled and seasonal calculations."""

import sys
from math import sqrt

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.stats import binom, norm

from analyze import GN, Z, limit, simulations
from calibration import envelope, rho_cut, scales
from extract import get_data, require
from seasonal import READ, need, witness


def feasible(v, e, t, r):
    # Independent check. For each TID use variables scaled by 20000/Ar:
    # normalized O, CO, and multiplier m. Common last variable is 20000*d.
    n = len(v)
    l = np.maximum(0, v - READ - t * (e + READ))
    h = v + READ + t * (e + READ)
    width = 3 * n + 1
    eq = np.zeros((n, width))
    ub = np.zeros((4 * n, width))
    limits = []
    for i in range(n):
        offset = 3 * i
        limits.extend([(0, None), (0, None), (20000 / h[i, 2], 20000 / l[i, 2])])
        for j in (0, 1):
            k = 4 * i + 2 * j
            ub[k : k + 2, offset + j] = [1, -1]
            ub[k : k + 2, offset + 2] = [-h[i, j], l[i, j]]
        eq[i, offset : offset + 2] = [-2 * r, 1]
        eq[i, -1] = -1
    limits.append((None, None))
    result = linprog(
        np.zeros(width),
        A_ub=ub,
        b_ub=np.zeros(4 * n),
        A_eq=eq,
        b_eq=np.zeros(n),
        bounds=limits,
        method="highs",
    )
    require(result.status in (0, 2), "LP solver failure")
    return result.success


def main(path):
    v, e, _x, _d = get_data(path)
    v, e = v[:10], e[:10]
    require(limit(v, e, z=20) == float("inf"), "Degenerate denominator")
    for fit in ("bars", "table_floor"):
        s = scales(v, e, fit)
        for r in [0.1, 0.25, 0.5, 0.75, 1.0]:
            t = need(v, s - READ, "paired", r)[0]
            require(feasible(v, s - READ, t + 0.00001, r), "Expected feasible")
            require(not feasible(v, s - READ, t - 0.00001, r), "Expected infeasible")
        for model in ["paired", "oxygen"]:
            w, q, c0, o0 = witness(v, s - READ, 2, model)
            require(
                np.all(abs(w - v[:, :3]) <= (READ + 2 * s)[:, :3] + 1e-6), "Bad example"
            )
            require(
                np.allclose(w[:, 0], q + o0 * w[:, 2])
                and np.allclose(w[:, 1], 2 * q + c0 * w[:, 2]),
                "Unbalanced",
            )
        for rho in (0, 0.25, 0.5, 1.0):
            # Evaluate variance by direct enumeration of all pairs.
            bound = 0.0
            for j in range(2):
                bound += sqrt(
                    sum(
                        a * b * (1 if i == k else rho)
                        for i, a in enumerate(s[:, j])
                        for k, b in enumerate(s[:, j])
                    )
                ) / len(v)
            _u, so, sc = envelope(v, s, Z, rho)
            require(abs(bound - so - sc) < 1e-8, "SD check")
            for z in (Z, GN):
                l = envelope(v, s, z, rho)[0]

                def gap(f, z=z, so=so, sc=sc):
                    return (
                        sum(2 * f * a - b for a, b in v[:, :2]) / len(v)
                        - (2 * f * READ[0] + READ[1])
                        - z * (2 * f * so + sc)
                    )

                require(abs(brentq(gap, 0.0, 4.0) - l) < 1e-8, "Inversion")
        for z in (GN, Z):
            for kind, f, _, n, k, p in simulations(v, s, z):
                if kind != "common_anticorrelated":
                    continue
                target = norm.cdf(v[:, 0].mean() * (1 - 2 * f) / sum(s.mean(0)[:2]) - z)
                a, b = binom.interval(0.999999, n, target)
                require(a <= k <= b, "Monte Carlo differs from analytical model")
    require(0.389 < limit(v, e) < 0.391, "Frozen bound")
    require(
        0.357 < rho_cut(v, scales(v, e, "table_floor"), Z) < 0.358, "Frozen threshold"
    )
    print(
        "PASS: extraction, 20 LP decisions, two examples per scale, SD, inversion and simulation checks"
    )


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
