from physics import *
from experiment import draw, prepare, design, estimate
from math import erfc, sqrt, exp, pi


def mimic():
    rows = []
    for P in [3000, 10000, 30000]:
        target = 0.5 * A * u
        mass = col("mass") * 1.98847e30
        G0 = 6.67430e-11
        w = 2 * np.pi / (P * YEAR)
        m = mass * 0
        for _ in range(10):
            radius = (G0 * (mass + m) / w**2) ** (1 / 3)
            m = target * radius**2 / G0
        assert np.max(abs(w * w * radius**3 / G0 / (mass + m) - 1)) < 1e-12
        for T, x in [(30, 0.25)] + [
            (t, 1)
            for t in (
                30,
                50,
                55,
                60,
                65,
                70,
                75,
                100,
                110,
                115,
                120,
                150,
                155,
                160,
                165,
                170,
            )
        ]:
            for share in [1, 0.5, 0]:
                nr = round(T * 50 * share)
                nt = T * 50 - nr
                info = target * 0
                for n, sky in [(nr, False), (nt, True)]:
                    if not n:
                        continue
                    t = ((np.arange(n) + 0.5) / n - 0.5) * T * YEAR
                    # Midpoint acceleration and perpendicular tangent define the orbital plane.
                    # Remove unknown intercept (and position velocity), never remove acceleration.
                    if sky:
                        e = (2 * np.sin(w * t / 2) ** 2) / w**2 - t * t / 2
                        h = (w * t - np.sin(w * t)) / w**2
                        e -= e.mean()
                        h -= t * (h @ t) / (t @ t)
                        sd = x * pc * AU * 1e-6
                    else:
                        e = np.sin(w * t) / w - t
                        h = 2 * np.sin(w * t / 2) ** 2 / w
                        h -= h.mean()
                        sd = x * 0.001
                    info += (2 if sky else 1) / 3 * target**2 * (e @ e + h @ h) / sd**2
                rows.append(
                    dict(
                        P=P,
                        T=T,
                        x=x,
                        rshare=share,
                        m_min=m.min() / 5.9722e24,
                        m_max=m.max() / 5.9722e24,
                        r_min=min(radius) / AU,
                        r_max=max(radius) / AU,
                        TV10=min(1.0, 0.5 * np.sqrt(0.1 * sum(info))),
                    )
                )
    write("mimic", rows)
    print(
        "independent floor 1e-11, eps=.5 TV10",
        np.sqrt(0.1 * np.sum((A * 0.5 * u / 1e-11) ** 2)) / 2,
    )


def control():
    rows = []
    tails = [erfc(4 / sqrt(2)), exp(-8), erfc(4 / sqrt(2)) + sqrt(2 / pi) * 4 * exp(-8)]
    for case in ("white", "clean", "base"):
        data = [[] for _ in range(3)]
        for b in range(16):
            pre = prepare(draw(838293 + b, 512), 30, case)
            for i, s in enumerate([1, 0, 0.5]):
                ds = design(pre, 30, s)
                v = estimate(ds, 1, 1, 0)
                assert np.array_equal(v[0], v[1])
                data[i].append(v)
        for i, k in enumerate(data):
            d = np.concatenate(k, axis=1)
            p = tails[i]
            q = d[0]
            expect = p * d[2].mean()
            se = q.std(ddof=1) / np.sqrt(len(q))
            if case != "base":
                assert abs(q.mean() - expect) < 6 * se
            rows.append(
                dict(
                    case=case,
                    df=i + 1,
                    n=len(q),
                    gaussian=expect,
                    observed=q.mean(),
                    se=se,
                    equal=int(np.all(q == d[1])),
                )
            )
    write("controls", rows)


def check():
    # WLS cross-check with intercept dummy columns and SVD on independent day scale
    import collections
    from select_stars import read

    allv = collections.defaultdict(dict)
    for r in read("visits"):
        if float(r["e_RV"] or 0) > 0:
            key = (r["Instr"], r["Mask"], int(r["JD"]))
            D = allv[r["hip"]]
            D[key] = min(float(r["e_RV"]) * 1000, D.get(key, np.inf))
    err = []
    spans = []
    for star in stars:
        D = allv[star["hip"]]
        groups = sorted(set(k[:2] for k in D))
        X = np.array(
            [[float(k[:2] == a) for a in groups] + [(k[2] - 51545) / 365.25] for k in D]
        )
        y = X / np.array(list(D.values()))[:, None]
        assert np.linalg.matrix_rank(y) == len(groups) + 1
        val = np.linalg.norm(np.linalg.pinv(y)[-1]) / YEAR
        err.append(abs(val / float(star["sigR"]) - 1))
    print("maximum relative radial SVD disagreement", max(err))
    assert max(err) < 1e-7
    for axis in ["LE", "LN"]:
        L = col(axis)
        t = -2 * L
        mu = 0.031
        chord = (mu * t + 0.5 * 1.3 * t * t) / t
        assert np.max(abs((mu - chord) / L - 1.3)) < 1.0e-13
    rows = []
    for T in (10, 30, 75, 150):
        for s in (1, 0.5, 0):
            sd, H, nr, nt = response(T, s)
            for n, sky in [(nr, False), (nt, True)]:
                if not n:
                    continue
                t = ((np.arange(n) + 0.5) / n - 0.5) * T
                X = np.stack(
                    [t * 0 + 1, t, t * t / 2] if sky else [t * 0 + 1, t], axis=1
                )
                f = np.linalg.pinv(X)[-1]
                w = 2 * np.pi / period
                signal = (
                    -np.cos(t[:, None] * w) / w**2
                    if sky
                    else np.sin(t[:, None] * w) / w
                )
                assert np.max(abs(f @ signal - H[int(sky)])) < 1e-9
                assert np.isclose(np.linalg.norm(f), fit(T, n, sky)[0], rtol=1.0e-10)
                # Additional arbitrary annual terms in each axis (more free than shared parallax)
                Y = np.column_stack([X, np.cos(2 * np.pi * t), np.sin(2 * np.pi * t)])
                inflation = np.linalg.norm(
                    np.linalg.pinv(Y)[X.shape[1] - 1]
                ) / np.linalg.norm(f)
                rows.append(
                    dict(
                        T=T,
                        rshare=s,
                        sky=int(sky),
                        n=n,
                        factor=np.linalg.norm(f),
                        annual=inflation,
                        gain_min=min(f @ signal),
                        gain_max=max(f @ signal),
                    )
                )
    write("transfer", rows)
    print("worst annual inflation", max(r["annual"] for r in rows))
    # independent present information trace
    mat = np.zeros((N, 3, 3))
    mat[:, 0, 0] = col("sigR") ** 2
    mat[:, 1, 1] = col("cee")
    mat[:, 1, 2] = mat[:, 2, 1] = col("cen")
    mat[:, 2, 2] = col("cnn")
    print(
        "joint TV",
        np.sqrt(
            0.1 * sum((A * u) ** 2 * np.trace(np.linalg.inv(mat), axis1=1, axis2=2) / 3)
        )
        / 2,
    )


if __name__ == "__main__":
    check()
    mimic()
    control()
