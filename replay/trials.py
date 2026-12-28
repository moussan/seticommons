"""Generate paired count distributions. Scratch files are local numeric arrays only."""

import sys, math
from pathlib import Path
from functools import lru_cache
import numpy as np
from physics import modes, A, N, col, stars, period, response
from experiment import draw, prepare, design
from select_stars import read, unique, write

GRID = (
    20,
    30,
    40,
    50,
    55,
    60,
    65,
    70,
    75,
    80,
    90,
    100,
    105,
    110,
    115,
    120,
    125,
    130,
    135,
    140,
    145,
    150,
    155,
    160,
    165,
    170,
    175,
    180,
    190,
    200,
)
ANCHORS = (30, 100, 150)
ARMS = {"R": (1, 1), "J": (0.5, 1), "S": (0, 1), "J4": (0.5, 4), "S4": (0, 4)}
CASES = (
    "clean",
    "shared3",
    "shared10",
    "local10",
    "sky10",
    "catalog",
    "leaky",
    "half",
    "weak",
    "combined",
    "mismatch",
    "mixed",
    "jointlocal",
)


def tail(k, r):
    a = math.erfc(r / math.sqrt(2))
    b = math.exp(-r * r / 2)
    return (a, b, a + math.sqrt(2 / math.pi) * r * b)[k - 1]


def radius(d, alpha):
    l, h = 0, 10
    for _ in range(60):
        m = (l + h) / 2
        if tail(d, m) > alpha:
            l = m
        else:
            h = m
    return (l + h) / 2


CUT = {
    i: {"tight": radius(i, tail(1, 4)), "loose": radius(i, tail(3, 4)), "old": 4.0}
    for i in [1, 2, 3]
}


@lru_cache(None)
def catalog():
    h = unique(read("hg"), "HIP")
    return np.array(
        [
            [
                float(h[r["hip"]][k])
                for k in ("plx", "e_plx", "e_pmRA", "e_pmDE", "pmRApmDEcor")
            ]
            for r in stars
        ]
    ).T


@lru_cache(None)
def nuisance(case):
    M, B = modes("base")
    if case in ("shared3", "mismatch"):
        B[:, :, 5:] *= 3
    if case == "shared10":
        B[:, :, 5:] *= 10
    if case == "sky10":
        B[:, :, 6:] *= 10
    if case == "local10":
        M[:, :, 4:] *= 10
    if case in ("catalog", "combined"):
        p, se, e, n, r = catalog()
        M[:, :, 0] *= (se / p / 2e-5)[:, None]
        L = np.zeros((N, 2, 2))
        L[:, 0, 0] = e
        L[:, 1, 0] = n * r
        L[:, 1, 1] = n * np.sqrt(1 - r * r)
        M[:, :, 1:3] = M[:, :, 1:3] @ (L / 0.0002)
    if case in ("mixed", "combined"):
        M[:, :, 3] *= 10
        M[:, :, 4:] *= 3
        B[:, :, 1] *= 10
        B[:, :, 2:5] *= 5
        B[:, :, 5:] *= 3
    if case == "jointlocal":
        M = np.concatenate([M, B], axis=2)
        B = B * 0
    return M, B


def setup(d, T, case):
    kind = "leaky" if case in ("leaky", "combined") else case
    p, orbit, bin_u, miss_u, recover_u, loss_u, engine_u, retain_u, vec, Z, g = d
    comp = bin_u < (0 if kind == "clean" else 0.4)
    leak = comp & (miss_u < (0.1 if kind == "leaky" else 0.02))
    solved = comp & ~leak & (period[p] <= 2 * T) & (recover_u < 0.8)
    keep = (~comp | leak | solved) & (loss_u >= 0.05)
    host = engine_u < 0.1
    keep1 = keep & (~host | (retain_u < (0.5 if case == "half" else 1)))
    M, B = nuisance(case)
    common = (Z @ B.reshape(-1, 9).T).reshape(g.shape)
    I = M @ M.transpose(0, 2, 1)
    if case == "mismatch":
        M, B = nuisance("base")
    C = M @ M.transpose(0, 2, 1) + B @ B.transpose(0, 2, 1)
    eps = 0.4 if case == "weak" else 0.5
    return (
        keep,
        keep1,
        common,
        I,
        C,
        vec * (host * A * eps)[..., None],
        g,
        p,
        orbit,
        leak,
    )


def scores(pre, T, arm):
    keep, keep1, y, I, C, signal, g, sd, nr, nt = design(pre, T, *ARMS[arm])
    V = np.eye(sd.shape[1]) * sd[:, :, None] ** 2
    W = np.linalg.inv(np.linalg.cholesky(C + V))
    R = np.linalg.cholesky(I + V)

    def mul(X, z):
        return np.einsum("ijk,bik->bij", X, z)

    a = mul(W, y) + mul(W @ R, g)
    d = mul(W, signal)

    def q(z):
        return np.einsum("bij,bij->bi", z, z)

    return q(a), q(a + d), sd.shape[1]


def ranks(T):
    # Independent reference per star conditional on surviving, use a conservative discrete rank.
    blocks = {arm: [] for arm in ARMS}
    for b in range(32):
        pre = setup(draw(180001 + b, 512), T, "base")
        for arm in ARMS:
            q = scores(pre, T, arm)[0]
            blocks[arm].append(np.where(pre[0], q, -np.inf))
    out = {}
    rows = []
    for arm, L in blocks.items():
        v = np.concatenate(L)
        m = np.isfinite(v).sum(axis=0)
        k = np.floor(0.015 * (m + 1)).astype(int)
        q = np.sort(v, axis=0)[-k, np.arange(N)]
        out[arm] = q
        for i in range(N):
            rows.append(
                dict(
                    T=T,
                    arm=arm,
                    hip=stars[i]["hip"],
                    m=m[i],
                    rank=k[i],
                    cut=np.sqrt(q[i]),
                    tail=k[i] / (m[i] + 1),
                )
            )
    write(f"rank{T}", rows)
    return out


def generate(T, case):
    base = case == "base"
    arms = ARMS if base else ("R", "J", "S")
    rank = ranks(T) if base else {}
    output = {}
    retained = []

    def add(key, pair, cut):
        output.setdefault(key, []).append(
            np.array(
                [((q > cut) & keep).sum(axis=1) for q, keep in zip(pair, pre[:2])],
                dtype=np.int16,
            )
        )

    for b in range(128 if base else 32):
        d = draw((210001 if base else 240001) + b, 512)
        pre = setup(d, T, case)
        retained.append(np.array([k.sum(axis=1) for k in pre[:2]], dtype=np.int16))
        for arm in arms:
            q0, q1, dim = scores(pre, T, arm)
            for tag, r in CUT[dim].items():
                if (
                    tag == "tight"
                    or base
                    or (case in ("mismatch", "shared3") and tag == "old")
                ):
                    add(arm + "_" + tag, (q0, q1), r * r)
            if arm in rank:
                add(arm + "_rank", (q0, q1), rank[arm])
            if arm == "R" and rank and T in ANCHORS:
                padding = (d[-1][:, :, 1:] ** 2).sum(axis=2)
                for tag in ("tight", "loose", "old"):
                    add("Pad_" + tag, (q0 + padding, q1 + padding), CUT[3][tag] ** 2)
    output["retained"] = retained
    Path("scratch").mkdir(exist_ok=True)
    np.savez(
        f"scratch/{case}{T}.npz",
        **{k: np.concatenate(v, axis=1) for k, v in output.items()},
    )
    print(case, T, flush=True)


if __name__ == "__main__":
    generate(int(sys.argv[1]), sys.argv[2])
