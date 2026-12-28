"""Common random numbers across configurations, independent universes across rows."""

import numpy as np
from physics import N, modes, A, period, amplitude, response
from math import sqrt


def directions(rng, shape):
    z = rng.uniform(-1, 1, shape)
    phi = rng.uniform(0, 2 * np.pi, shape)
    h = np.sqrt(1 - z * z)
    return np.stack([z, h * np.cos(phi), h * np.sin(phi)], axis=-1)


def draw(seed, n):
    rng = np.random.default_rng(seed)
    sh = (n, N)
    p = rng.integers(32, size=sh)
    m = rng.integers(3, size=sh)
    orbit = directions(rng, sh) * amplitude[np.arange(N), m, p, None]
    return (
        p,
        orbit,
        rng.random(sh),
        rng.random(sh),
        rng.random(sh),
        rng.random(sh),
        rng.random(sh),
        rng.random(sh),
        directions(rng, sh),
        rng.standard_normal((n, 9)),
        rng.standard_normal(sh + (3,)),
    )


def prepare(draws, T, case):
    p, orbit, bin_u, miss_u, recover_u, loss_u, engine_u, retain_u, vec, Z, g = draws
    companion = bin_u < (0.0 if case in ("clean", "white") else 0.4)
    leak = companion & (miss_u < (0.10 if case == "leaky" else 0.02))
    solved = companion & ~leak & (period[p] <= 2 * T) & (recover_u < 0.80)
    keep = (~companion | leak | solved) & (loss_u >= 0.05)
    host = engine_u < 0.1
    keep1 = keep & (~host | (retain_u < ({"half": 0.5, "blind": 0}.get(case, 1))))
    M, B = modes(case)
    common = (Z @ B.reshape(-1, 9).T).reshape(g.shape)
    I = M @ M.transpose(0, 2, 1)
    C = I + B @ B.transpose(0, 2, 1)
    if case == "radial":
        vec = np.zeros_like(vec)
        vec[:, :, 0] = np.sign(draws[8][:, :, 0])
    if case == "plane":
        vec = vec.copy()
        vec[:, :, 0] = 0
        vec /= np.linalg.norm(vec, axis=2, keepdims=True)
    signal = vec * (host * A)[..., None]
    return keep, keep1, common, I, C, signal, g, p, orbit, leak


def design(pre, T, share, cost=1):
    keep, keep1, common, I, C, signal, g, p, orbit, leak = pre
    sd, H, nr, nt = response(T, share, cost)
    y = common.copy()
    y[leak] += orbit[leak] * H[:, p[leak]].T
    j = slice(0, 1) if nt == 0 else slice(1, 3) if nr == 0 else slice(0, 3)
    return (
        keep,
        keep1,
        y[:, :, j],
        I[:, j, j],
        C[:, j, j],
        signal[:, :, j],
        g[:, :, j],
        sd[:, j],
        nr,
        nt,
    )


def estimate(ds, x, ratio, eps):
    keep, keep1, y, I, C, signal, g, sd, nr, nt = ds
    q = sd * x
    if nt:
        q[:, -2:] *= ratio
    V = np.eye(q.shape[1]) * q[:, :, None] ** 2
    R = np.linalg.cholesky(I + V)
    W = np.linalg.inv(np.linalg.cholesky(C + V))

    def apply(m, z):
        return np.einsum("ijk,bik->bij", m, z)

    a = apply(W, y) + apply(W @ R, g)
    d = apply(W, signal) * eps

    def counts(a, keep):
        return ((np.einsum("bij,bij->bi", a, a) > 16) & keep).sum(axis=1)

    return counts(a, keep), counts(a + d, keep1), keep.sum(axis=1), keep1.sum(axis=1)


def interval(x):
    z = 1.959963984540054
    n = len(x)
    p = x.mean()
    c = z * z / n
    h = z * sqrt(p * (1 - p) / n + c / (4 * n))
    return (p + c / 2 - h) / (1 + c), (p + c / 2 + h) / (1 + c)


def stats(data, k=None):
    n0, n1, keep, keep1 = data
    if k == None:
        k = int(np.quantile(n0, 0.9, method="inverted_cdf"))
    q0 = n0 <= k
    q1 = n1 <= k
    lo0, hi0 = interval(q0)
    lo1, hi1 = interval(q1)
    eff = (n1 - n0) * 10
    return dict(
        n=len(n0),
        k=k,
        p0=q0.mean(),
        p1=q1.mean(),
        lo0=lo0,
        hi0=hi0,
        lo1=lo1,
        hi1=hi1,
        mean0=n0.mean(),
        mean1=n1.mean(),
        eff=eff.mean(),
        se=eff.std(ddof=1) / sqrt(len(eff)),
        keep0=keep.mean(),
        keep1=keep1.mean(),
        useful=int(q0.mean() >= 0.9 and q1.mean() <= 0.05),
    )


def record(config, data, k=None):
    case, T, s, c, x, ratio, eps = config
    return dict(
        case=case,
        T=T,
        rshare=s,
        cost=c,
        x=x,
        ratio=ratio,
        eps=eps,
        nR=response(T, s, c)[2],
        nT=response(T, s, c)[3],
        **stats(data, k),
    )
