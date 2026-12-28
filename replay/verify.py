"""Aggregate design grids and validate IDs and positional agreement independently."""

from select_stars import read, write, unique
from physics import stars
import csv, math
from pathlib import Path


def rows(k):
    return list(csv.DictReader(open("out/" + k + ".csv")))


def astrometry():
    s = unique(read("std"), "hip")
    h = unique(read("hg"), "HIP")
    out = []
    for b in stars:
        i = b["hip"]
        r = s[i]
        g = h[i]
        epoch = float(r["Epoch"])
        assert int(r["N"]) == int(b["nraw"])
        ra = math.remainder(float(b["ra"]) - float(r["RA_ICRS"]), 360)
        e = ra * 3600 * math.cos(math.radians(float(b["dec"])))
        n = (float(b["dec"]) - float(r["DE_ICRS"])) * 3600
        de = e - float(b["muE"]) * (float(g["EpochRAgaia"]) - epoch) / 1000
        dn = n - float(b["muN"]) * (float(g["EpochDEgaia"]) - epoch) / 1000
        out.append(
            dict(
                hip=i,
                source_id=b["source_id"],
                raw_sep=math.hypot(e, n),
                prop_sep=math.hypot(de, dn),
            )
        )
    write("positions", out)
    print(
        "max raw, propagated separation (arcsec)",
        *[max(x[k] for x in out) for k in ("raw_sep", "prop_sep")],
    )


from trials import *
from experiment import estimate
from collections import Counter


def check_frame():
    g = unique(read("gcs"), "recno")
    for k in ("clmass", "chmass", "fb"):
        vals = [g[r["recno"]][k] for r in stars]
        print(
            k,
            (
                Counter(vals)
                if k == "fb"
                else (
                    np.mean([float(x) for x in vals if x]),
                    sum(bool(x) for x in vals),
                )
            ),
        )
    p, se, e, n, r = catalog()
    print(
        "median HGCA relative to targets",
        np.median(se / p / 2e-5),
        np.median(e / 0.0002),
        np.median(n / 0.0002),
    )
    print(
        "proper motion 100yr max radians",
        np.hypot(col("muE"), col("muN")).max() * 100 * np.pi / 648000000,
    )
    rows = []
    for T in (30, 60, 75, 100, 115, 150):
        for arm, (s, c) in ARMS.items():
            sd, H, nr, nt = response(T, s, c)
            assert nr + c * nt <= T * 50 and T * 50 - nr - c * nt < c
            rows.append(
                dict(
                    T=T,
                    arm=arm,
                    nR=nr,
                    nS=nt,
                    slots=nr + c * nt,
                    median_r=sd[0, 0] * 1.0e-13,
                    median_s=np.median(sd[:, 1]) * 1.0e-13,
                    retained=N
                    * 0.95
                    * (0.608 + 0.392 * 0.8 * (period <= 2 * T).mean()),
                )
            )
    write("design", rows)


def check_sim():
    d = draw(913019, 512)
    for T in ANCHORS:
        a = prepare(d, T, "base")
        b = setup(d, T, "base")
        for arm in ARMS:
            q0, q1, dim = scores(b, T, arm)
            v = estimate(design(a, T, *ARMS[arm]), 1, 1, 0.5)
            assert np.array_equal(((q0 > 16) & b[0]).sum(axis=1), v[0])
            assert np.array_equal(((q1 > 16) & b[1]).sum(axis=1), v[1])
    for k, c in CUT.items():
        for tag, i in [("tight", 1), ("loose", 3)]:
            assert abs(tail(k, c[tag]) - tail(i, 4)) < 1e-14
    print("original simulator count identity and chi-tail checks passed")
    rows = []
    for T in (100,):
        count = Counter()
        total = 0
        for b in range(32):
            d = draw(298701 + b, 512)
            z = setup(d, T, "clean")
            total += z[0].sum()
            for arm in ("R", "J", "S"):
                q, _, k = scores(z, T, arm)
                for tag, r in CUT[k].items():
                    count[arm, tag, k] += int(((q > r * r) & z[0]).sum())
        for (arm, tag, k), v in count.items():
            rows.append(
                dict(
                    arm=arm,
                    screen=tag,
                    dimension=k,
                    target=tail(k, CUT[k][tag]),
                    hits=v,
                    retained=total,
                    rate=v / total,
                )
            )
    write("clean_tails", rows)


def precision():
    vals = {}
    for b in range(32):
        p = prepare(draw(318771 + b, 512), 30, "base")
        for arm, xs in [
            ("R", [0.30, 0.35]),
            ("J", [0.20, 0.225, 0.25]),
            ("S", [0.033, 0.035]),
        ]:
            ds = design(p, 30, *ARMS[arm])
            for x in xs:
                v = estimate(ds, x, 1, 0.5)
                vals.setdefault((arm, x), []).append(v[:2])
    out = []
    for (arm, x), v in vals.items():
        n0, n1 = np.concatenate(v, axis=1)
        for k in ([4, 5] if arm == "J" else [4]):
            p = (n0 <= k).mean()
            q = (n1 <= k).mean()
            out.append(
                dict(
                    arm=arm,
                    x=x,
                    k=k,
                    n=len(n0),
                    p0=p,
                    p1=q,
                    se0=math.sqrt(p * (1 - p) / len(n0)),
                    se1=math.sqrt(q * (1 - q) / len(n1)),
                )
            )
    write("original_precision", out)


if __name__ == "__main__":
    astrometry()
    check_frame()
    check_sim()
    precision()
