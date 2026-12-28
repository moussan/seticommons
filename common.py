import numpy as np, csv, hashlib, erfa
from scipy.spatial import cKDTree
from pathlib import Path
from types import SimpleNamespace

out = Path("results")
out.mkdir(exist_ok=True)


def write(name, rows):
    with open(out / (name + ".csv"), "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def rows(name):
    with open("data/" + name + ".csv") as f:
        return list(csv.DictReader(f))


def vec(ra, dec):
    a, b = np.radians(ra), np.radians(dec)
    return np.stack((np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)), axis=-1)


def catalog(wide=False):
    reject = []
    stars = {}
    for origin in ["all", "sample_compact"]:
        for r in rows(origin):
            i = int(r["source_id"])
            if origin != "all" and r["sample"] != "KF21":
                continue
            if float(r["parallax"]) / float(r["parallax_error"]) < 5:
                reject.append(dict(source_id=i, reason="low_SNR", group="", split=""))
                continue
            if i in stars:
                reject.append(
                    dict(source_id=i, reason="IRSA_duplicate", group="", split="")
                )
            stars[i] = r
    ids = np.array(sorted(stars))
    g = SimpleNamespace(ids=ids)
    for (
        key
    ) in "ra dec pmra pmdec parallax parallax_error pmra_error pmdec_error radial_velocity radial_velocity_error".split():
        setattr(g, key, np.array([float(stars[i][key] or "nan") for i in ids]))
    g.kf = np.array(["sample" in stars[i] for i in ids])
    g.d = 1000 / g.parallax
    assert np.isfinite([g.ra, g.dec, g.d, g.pmra, g.pmdec]).all()
    g.rv = np.nan_to_num(g.radial_velocity)
    g.rve = np.nan_to_num(g.radial_velocity_error, nan=50)
    u = vec(g.ra, g.dec)
    parent = np.arange(len(ids))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for v, rad in [
        (u, 2 * np.sin(np.radians((20 if wide else 10) / 120))),
        (u * g.d[:, None], 0.5 if wide else 0.2),
    ]:
        for i, j in sorted(cKDTree(v).query_pairs(rad)):
            a, b = root(i), root(j)
            parent[max(a, b)] = min(a, b)
    group = ids[[root(i) for i in range(len(ids))]]
    g.group = group
    g.split = np.array(
        [
            (
                "dev"
                if int.from_bytes(
                    hashlib.sha256(f"etz28:{i}".encode()).digest()[:8], "big"
                )
                % 3
                == 0
                else "test"
            )
            for i in group
        ]
    )
    rep = {}
    for i in np.lexsort((ids, g.d)):
        if group[i] in rep:
            reject.append(
                dict(
                    source_id=ids[i],
                    reason="group_secondary",
                    group=group[i],
                    split=g.split[i],
                )
            )
        else:
            rep[group[i]] = i
    _, ix, count = np.unique(group, return_inverse=True, return_counts=True)
    g.n = count[ix]
    ix = np.sort(list(rep.values()))
    write(("wide_" if wide else "") + "excluded", reject)
    return SimpleNamespace(**{k: v[ix] for k, v in vars(g).items()})


# Rectilinear apparent catalog at J2016.0. Light time in Julian years.
LT = 3.261563777
MAS = np.pi / (180 * 3600000)
K = 31557600 / 3.085677581491367e13
years = np.arange(-12000, 12001, 10)
poles = erfa.ltecm(years.astype(float))[:, 2, :]


def directions(g, ii, d, ma, mb, rv, year, delay=0):
    a, b = np.radians(g.ra[ii]), np.radians(g.dec[ii])
    u = vec(g.ra[ii], g.dec[ii])
    east = np.stack((-np.sin(a), np.cos(a), np.zeros_like(a)), axis=-1)
    north = np.cross(u, east)
    x = d[..., None] * u
    v = K * rv[..., None] * u + (d * MAS * (1 + rv * K * LT))[..., None] * (
        ma[..., None] * east + mb[..., None] * north
    )
    dt = (year - 2016) / (1 + rv * K * LT)
    for _ in range(2):
        now = x + dt[..., None] * v
        dt = year - 2016 - LT * (np.linalg.norm(now, axis=-1) - d)
    if np.ndim(delay):
        now = now[..., None, :]
        v = v[..., None, :]
    then = now - delay[..., None] * v if np.ndim(delay) else now
    r = np.linalg.norm(then, axis=-1)
    te = (
        (year[..., None] if np.ndim(year) and np.ndim(delay) else year)
        - delay
        - LT * (np.linalg.norm(now, axis=-1) + r)
    )
    return then / r[..., None], te


def member(u, epoch, fixed=False):
    if fixed:
        pole = erfa.ltecm(2000.0)[2]
    else:
        z = (epoch - years[0]) / 10
        j = z.astype(int)
        assert j.min() >= 0 and j.max() + 1 < len(years)
        pole = poles[j] + (z - j)[..., None] * (poles[j + 1] - poles[j])
    return np.abs(np.sum(u * pole, axis=-1)) < np.sin(np.radians(0.264))


def nominal(g, n=256):
    args = g, slice(None), g.d, g.pmra, g.pmdec, g.rv, 2027.5
    u, _ = directions(*args)
    A = member(u, np.full(len(u), 2027.5))
    P = np.zeros(len(A))
    for j in range(0, len(A), 512):
        sl = slice(j, j + 512)
        u, t = directions(
            g,
            sl,
            g.d[sl],
            g.pmra[sl],
            g.pmdec[sl],
            g.rv[sl],
            2027.5,
            10 ** ((np.arange(n) + 0.5) * 3 / n),
        )
        P[sl] = member(u, t).mean(axis=-1)
    return A, P


def limit(sefd=10.3, seconds=300):
    return (
        4
        * np.pi
        * (3.085677581491367e16) ** 2
        * 1e-26
        * 10
        * sefd
        * np.sqrt(2.79 / (2 * seconds))
    )


def survival(threshold, alpha, lo, hi):
    x = np.clip(threshold, lo, hi)
    if alpha == 1:
        return np.log(hi / x) / np.log(hi / lo)
    return (x ** (1 - alpha) - hi ** (1 - alpha)) / (
        lo ** (1 - alpha) - hi ** (1 - alpha)
    )
