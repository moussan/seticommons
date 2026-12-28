"""Paired survey-power contrasts. Resample whole universes jointly by arm."""

from decisions import *


def paired(P, Q, rng):
    # Shared RNG for the two arms. Different random draws for training and held-out histograms.
    m, n = int(P.max() + 1), int(Q.max() + 1)
    w = np.bincount(P.astype(int) * n + Q, minlength=m * n) / len(P)
    nz = np.flatnonzero(w)
    p = rng.multinomial(len(P), w[nz], size=BOOT) / len(P)
    a = np.zeros((BOOT, m))
    b = np.zeros((BOOT, n))
    for j, k in enumerate(nz):
        a[:, k // n] += p[:, j]
        b[:, k % n] += p[:, j]
    return a, b


def contrast(r, j, which, rng):
    n = r.shape[1] // 2
    if which == "detect":
        r = r.max() - r
        j = j.max() - j
    i = int(which == "exclude")
    c = paired(r[i, :n], j[i, :n], rng)
    v = paired(r[1 - i, n:], j[1 - i, n:], rng)

    def score(p, q):
        k, g = rules(p, 0.05)
        # Some resampled cutoffs lie beyond the last validation count.
        if q.shape[1] < p.shape[1]:
            q = np.pad(q, [(0, 0), (0, p.shape[1] - q.shape[1])])
        return rate(q, k, g)

    d = score(c[1], v[1]) - score(c[0], v[0])

    def power(x):
        k, g = rules(hist(x[i, :n], int(x.max() + 1)), 0.05)
        return rate(hist(x[1 - i, n:], int(x.max() + 1)), k, g)

    return dict(
        delta=power(j) - power(r),
        lo=np.quantile(d, 0.025),
        hi=np.quantile(d, 0.975),
        se=d.std(ddof=1),
    )


if __name__ == "__main__":
    rows = []
    rng = np.random.default_rng(763350)
    for T in ANCHORS:
        a = readcounts(T, "base")
        for tag in ("tight", "loose", "old", "rank"):
            for arm in ("J", "S", "J4", "S4"):
                for which in ("detect", "exclude"):
                    rows.append(
                        dict(
                            T=T,
                            screen=tag,
                            arm=arm,
                            test=which,
                            **contrast(a["R_" + tag], a[arm + "_" + tag], which, rng),
                        )
                    )
    write("paired", rows)
