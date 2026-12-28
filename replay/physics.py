"""Coordinates [radial,east,north]. Acceleration unit 1e-13 SI."""

import csv
import numpy as np
from select_stars import YEAR, AU, write
from functools import lru_cache

stars = list(csv.DictReader(open("out/stars.csv")))
N = len(stars)


def col(k):
    return np.array([float(r[k]) for r in stars])


pc = col("pc")
d = pc * AU * 648000 / np.pi
u = 1e-13
A = col("ceiling") / u
a, b = map(np.deg2rad, [col("ra"), col("dec")])
ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
E = np.array(
    [[ca * cb, sa * cb, sb], [-sa, ca, a * 0], [-ca * sb, -sa * sb, cb]]
).transpose(2, 0, 1)
G = np.array(
    [
        [-0.0548755604, -0.8734370902, -0.4838350155],
        [0.4941094279, -0.4448296300, 0.7469822445],
        [-0.8676661490, -0.1980763734, 0.4559837762],
    ]
)
assert np.max(abs(E @ E.transpose(0, 2, 1) - np.eye(3))) < 1e-12


def modes(case):
    # Independent Gaussian columns: fractional d, proper motion E/N, absolute vr, residual xyz
    mu = np.stack([col("muE"), col("muN")], axis=1)
    rate = np.pi / 648000000 / YEAR
    w = mu * rate
    v = col("vr") * 1000
    M = np.zeros((N, 3, 7))
    M[:, 0, 0] = np.sum(w * w, axis=1) * d / u
    M[:, 0, 1:3] = 2 * d[:, None] * w * rate / u
    M[:, 1:, 1:3] = (-2 * v * rate / u)[:, None, None] * np.eye(2)
    M[:, 1:, 3] = -2 * w / u
    # Shared columns: parallax zero, velocity zero, gravity, RV drift, sky dipole
    B = np.zeros((N, 3, 9))
    B[:, 0, 0] = -M[:, 0, 0] * 0.0002 * pc / 1000
    B[:, :, 1] = M[:, :, 3] * (100 if case == "zero100" else 0.1)
    J = E @ G.T
    B[:, :, 2:5] = (
        J
        * (J[:, 0, :] * d[:, None] * np.array([1, -1, -6]) * 1e-30 * 0.01 / u)[
            :, None, :
        ]
    )
    B[:, 0, 5] = 0.15
    B[:, 1:, 6:] = 0.15 * E[:, 1:, :]
    M[:, :, :4] *= np.array([2.0e-5, 0.0002, 0.0002, 0.3])
    M[:, :, 4:] = 0.15 * np.eye(3)
    if case == "ten":
        M *= 10
        B *= 10
    if case == "local":
        B *= 0
    if case == "drift":
        B[:, :, 5:] *= 30
    if case == "diagonal":
        extra = np.sqrt(np.sum(B**2, axis=2))
        M = np.concatenate([M, extra[:, :, None] * np.eye(3)], axis=2)
        B *= 0
    if case == "white":
        M *= 0
        B *= 0
    return M, B


period = 10 * 300 ** ((np.arange(32) + 0.5) / 32)
M2 = np.array([1, 10, 300]) * 5.9722e24
amplitude = (
    6.67430e-11
    * M2[None, :, None]
    / u
    / (
        6.67430e-11
        * (col("mass")[:, None, None] * 1.98847e30 + M2[None, :, None])
        * (period * YEAR / (2 * np.pi)) ** 2
    )
    ** (2 / 3)
)


@lru_cache(None)
def fit(T, n, sky):
    t = T * ((np.arange(n) + 0.5) / n - 0.5)
    z = t * t - np.mean(t * t) if sky else t
    weights = (2 if sky else 1) * z / (z @ z)
    x = 2 * np.pi / period
    # unit acceleration cos(omega t) at t=0
    gain = weights @ (
        (1 - np.cos(t[:, None] * x)) / x**2 if sky else np.sin(t[:, None] * x) / x
    )
    assert abs(weights @ (t * t / 2 if sky else t) - 1) < 1e-12
    return np.linalg.norm(weights), gain


def response(T, rshare, cost=1):
    out = np.zeros((N, 3))
    H = np.zeros((3, 32))
    nr = round(T * 50 * rshare)
    nt = int((T * 50 - nr) / cost)
    if nr:
        q, H[0] = fit(T, nr, False)
        out[:, 0] = q * 0.001 / YEAR / u
    if nt:
        q, H[1] = fit(T, nt, True)
        H[2] = H[1]
        out[:, 1:] = q * pc[:, None] * AU * 1.0e-6 / YEAR**2 / u
    return out, H, nr, nt


def now():
    R = col("sigR")
    C = np.array([[col("cee"), col("cen")], [col("cen"), col("cnn")]]).transpose(
        2, 0, 1
    )
    lam = np.linalg.eigvalsh(C)
    Z = col("ceiling")
    rows = []
    for name, e in [
        ("R", R),
        ("T", np.sqrt(lam[:, 0])),
        ("J", np.minimum(R, np.sqrt(lam[:, 0]))),
    ]:
        s = Z / e
        # isotropic second moment, joint independent formal blocks
        info = (
            Z**2
            * (
                (R**-2 if name != "T" else 0)
                + ((1 / lam).sum(axis=1) if name != "R" else 0)
            )
            / 3
        )
        rows.append(
            dict(
                mode=name,
                bestHIP=stars[s.argmax()]["hip"],
                best_sigma=min(e),
                median_sigma=np.median(e),
                best_4sigma_gap=4 / max(s),
                median_gap=np.median(4 / s),
                TV10=np.sqrt(0.1 * sum(info)) / 2,
                TV100=np.sqrt(sum(info)) / 2,
            )
        )
    write("present", rows)
    M, B = modes("base")
    cols = np.concatenate([M, B], axis=2)
    rows = []
    for name, x in zip(
        [
            "distance",
            "muE",
            "muN",
            "vr",
            "r",
            "e",
            "n",
            "parallax_zero",
            "vr_zero",
            "GC",
            "rotation",
            "pole",
            "drift",
            "dipX",
            "dipY",
            "dipZ",
        ],
        cols.transpose(2, 0, 1),
    ):
        rows.append(
            dict(
                source=name,
                **{j: np.median(abs(y)) * u for j, y in zip("REN", x.T)},
                maxnorm=np.linalg.norm(x, axis=1).max() * u,
            )
        )
    write("budget", rows)
    print(
        "min angle arcsec",
        np.degrees(np.arccos(np.max(E[:, 0] @ E[:, 0].T - np.eye(N)))) * 3600,
    )
    print("ceiling ratio R:T", np.sum(R < np.sqrt(lam[:, 0])))
    print("sky sigma eigen median", np.median(np.sqrt(lam), axis=0))
    print("raw/used", sum(col("nraw")), sum(col("nused")))
    print(
        "span pct", np.percentile((col("JDmax") - col("JDmin")) / 365.25, [0, 50, 100])
    )


if __name__ == "__main__":
    now()
