"""Generate paired physical scenarios independently of rank selection."""

from common import *
from collections import defaultdict

N = 512


def visits():
    return [
        dict(r, mode="wide" if p else r["mode"])
        for p in ("", "wide_")
        for r in csv.DictReader(open(out / (p + "visits.csv")))
    ]


def run():
    g = catalog()
    v = visits()
    ids = np.array(sorted({int(r["source_id"]) for r in v}))
    ix = np.searchsorted(g.ids, ids)
    assert np.array_equal(g.ids[ix], ids)
    g = SimpleNamespace(**{k: v[ix] for k, v in vars(g).items()})
    rng = np.random.default_rng(28001)
    hi = 10 ** rng.uniform(14, 18, (N, 1))
    cap = 10 ** rng.uniform(2, 3.5, (N, 1))
    sefd = rng.uniform(8.2, 12.4, (N, 1))
    d = 1000 / rng.normal(g.parallax, g.parallax_error, (N, len(ids)))
    assert np.all(d > 0)
    ma = rng.normal(g.pmra, g.pmra_error, d.shape)
    mb = rng.normal(g.pmdec, g.pmdec_error, d.shape)
    rv = rng.normal(g.rv, g.rve, d.shape)
    err = rng.normal(0, 1000, d.shape)
    abc = np.isin(ids, [int(r["source_id"]) for r in v if r["policy"] != "D"])

    def visibility(j, n, stress=False):
        sl = slice(j, j + 4)
        year = 2027.5 + err[sl] if stress else 2027.5
        delays = cap[sl, :, None] ** ((np.arange(n) + 0.5) / n)
        # Broadcast per-object epochs only after solving motion.
        u, t = directions(g, slice(None), d[sl], ma[sl], mb[sl], rv[sl], year, delays)
        return member(u, t).mean(axis=-1), member(u, t, True).mean(axis=-1)

    P = np.zeros_like(d)
    fixed = P.copy()
    noisy = P.copy()
    for j in range(0, N, 4):
        P[j : j + 4], fixed[j : j + 4] = visibility(j, 64)
        noisy[j : j + 4] = visibility(j, 64, True)[0]
        if j % 64 == 0:
            print("draw", j, flush=True)
    # Full ABC convergence on a subset of columns.
    q = SimpleNamespace(**{k: v[abc] for k, v in vars(g).items()})
    fine = P.copy()
    for j in range(0, N, 4):
        sl = slice(j, j + 4)
        delays = cap[sl, :, None] ** ((np.arange(256) + 0.5) / 256)
        u, t = directions(
            q,
            slice(None),
            d[sl][:, abc],
            ma[sl][:, abc],
            mb[sl][:, abc],
            rv[sl][:, abc],
            2027.5,
            delays,
        )
        fine[sl, abc] = member(u, t).mean(axis=-1)
    print(
        "mean and max abs P error",
        np.abs(fine[:, abc] - P[:, abc]).mean(),
        np.abs(fine - P).max(),
    )
    np.savez(
        "scenario_cache.npz",
        ids=ids,
        d=d,
        hi=hi,
        cap=cap,
        sefd=sefd,
        P=P,
        fixed=fixed,
        noisy=noisy,
        fine=fine,
    )


if __name__ == "__main__":
    run()
