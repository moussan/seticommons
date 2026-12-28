"""Empirical discrete ROC with independent calibration and evaluation."""

import numpy as np
from math import sqrt, log
from trials import ARMS, GRID, CASES, ANCHORS, CUT, tail, response
from select_stars import write
from pathlib import Path

BOOT = 1200


def readcounts(T, case):
    with np.load(f"scratch/{case}{T}.npz", allow_pickle=False) as f:
        return dict(f)


def hist(v, m):
    return np.bincount(v, minlength=m) / len(v)


def rules(cal, alpha):
    f = np.cumsum(cal, axis=-1)
    k = (f < alpha).sum(axis=-1)
    a = np.take_along_axis(f, k[..., None], axis=-1)[..., 0]
    h = np.take_along_axis(cal, k[..., None], axis=-1)[..., 0]
    assert np.all(h > 0)
    return k, np.clip(1 - (a - alpha) / h, 0, 1)


def rate(P, k, gamma):
    c = np.cumsum(P, axis=-1)
    return (
        np.take_along_axis(c, k[..., None], axis=-1)[..., 0]
        - (1 - gamma) * np.take_along_axis(P, k[..., None], axis=-1)[..., 0]
    )


def calibrate(c, v0, v1, sign, alpha, rng):
    # sign -1 flips the high-count tail to a lower-tail problem
    if sign < 0:
        origin = max(c.max(), v0.max(), v1.max())
        c, v0, v1 = [origin - x for x in (c, v0, v1)]
    else:
        origin = 0
    m = max(c.max(), v0.max(), v1.max()) + 1
    C, P, Q = [hist(v, m) for v in (c, v0, v1)]
    k, g = rules(C, alpha)
    assert abs(rate(C, k, g) - alpha) < 1e-10
    cb = rng.multinomial(len(c), C, size=BOOT) / len(c)
    kb, gb = rules(cb, alpha)
    out = dict(k=int(origin + sign * k), gamma=float(g), target=alpha)
    for x, p in [("size", P), ("power", Q)]:
        out[x] = float(rate(p, k, g))
        out["whole_" + x] = float(rate(p, k, 0.0))
        out["incl_" + x] = float(rate(p, k, 1.0))
        vb = rng.multinomial(len(v0), p, size=BOOT) / len(v0)
        z = rate(vb, kb, gb)
        out[x + "_lo"], out[x + "_hi"] = np.clip(np.quantile(z, [0.025, 0.975]), 0, 1)
        out[x + "_se"] = z.std(ddof=1)
    return out


def process(T, case):
    a = readcounts(T, case)
    b = readcounts(T, "base") if case == "mismatch" else a
    n = a["retained"].shape[1] // 2
    z = a["retained"][:, n:].mean(axis=1)
    rng = np.random.default_rng(81471 + T + 1000 * (["base"] + list(CASES)).index(case))
    stats = []
    decisions = []
    for key in sorted(a):
        if key == "retained":
            continue
        arm, tag = key.split("_")
        dim = 1 if arm == "R" else (2 if arm.startswith("S") else 3)
        _, _, nr, ns = response(T, *ARMS["R" if arm == "Pad" else arm])
        v, w = a[key][:, n:]
        c, d = b[key][:, : b[key].shape[1] // 2]
        r, s = a["R_" + tag][:, n:]
        diff = (w - v) * 10
        delta = diff - 10 * (s - r)
        meta = dict(case=case, T=T, arm=arm, screen=tag, n=n, ncal=len(c), nR=nr, nS=ns)
        k = 5 if dim == 3 else 4
        stats.append(
            dict(
                **meta,
                k=k,
                oldp0=np.mean(v <= k),
                oldp1=np.mean(w <= k),
                ge6_0=np.mean(v >= 6),
                ge6_1=np.mean(w >= 6),
                retained0=z[0],
                retained1=z[1],
                star0=v.mean() / z[0],
                K0=v.mean(),
                K1=w.mean(),
                excess=diff.mean(),
                se=diff.std(ddof=1) / sqrt(n),
                deltaR=delta.mean(),
                deltaSE=delta.std(ddof=1) / sqrt(n),
            )
        )
        for name, cal, v0, v1, sign, alpha in [
            ("detect", c, v, w, -1, 0.05),
            ("exclude", d, w, v, 1, 0.05),
            ("p90", c, v, w, 1, 0.90),
        ]:
            for guard in ([0, 1] if name != "p90" and tag == "tight" else [0]):
                target = alpha - guard * sqrt(log(20) / (2 * len(cal)))
                f = calibrate(cal, v0, v1, sign, target, rng)
                decisions.append(dict(**meta, test=name, guard=guard, **f))
    return stats, decisions


def crossings(decisions):
    rows = []
    for arm in ARMS:
        for tag in ("tight", "loose", "old", "rank"):
            for test in ("detect", "exclude", "p90"):
                for guard in ([0, 1] if tag == "tight" and test != "p90" else [0]):
                    d = [
                        r
                        for r in decisions
                        if (r["case"], r["arm"], r["screen"], r["test"], r["guard"])
                        == ("base", arm, tag, test, guard)
                    ]
                    assert [r["T"] for r in d] == list(GRID)

                    def first(k):
                        return next(
                            (
                                r["T"]
                                for r in d
                                if (r[k] <= 0.05 if test == "p90" else r[k] >= 0.90)
                            ),
                            None,
                        )

                    t = first("power")
                    rows.append(
                        dict(
                            arm=arm,
                            screen=tag,
                            test=test,
                            guard=guard,
                            first=t,
                            optimistic=first(
                                "power_lo" if test == "p90" else "power_hi"
                            ),
                            clear=first("power_hi" if test == "p90" else "power_lo"),
                            whole=first("whole_power") if test != "p90" else None,
                            later_failures=sum(
                                (
                                    r["power"] > 0.05
                                    if test == "p90"
                                    else r["power"] < 0.90
                                )
                                for r in d
                                if t and r["T"] > t
                            ),
                        )
                    )
    return rows


if __name__ == "__main__":
    stats = []
    decisions = []
    for case in ("base",) + CASES:
        for T in (GRID if case == "base" else ANCHORS):
            s, d = process(T, case)
            stats.extend(s)
            decisions.extend(d)
    write("counts", stats)
    write("decisions", decisions)
    write("crossings", crossings(decisions))
    write(
        "tails",
        [
            dict(dim=k, screen=t, cut=x, alpha=tail(k, x))
            for k, v in CUT.items()
            for t, x in v.items()
        ],
    )
