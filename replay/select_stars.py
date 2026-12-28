import numpy as np, csv, math
from collections import Counter, defaultdict
from pathlib import Path

YEAR = 31557600.0
AU = 149597870700.0


def read(k):
    return list(csv.DictReader(open("data/" + k + ".csv")))


def unique(rows, k):
    c = Counter(r[k] for r in rows)
    return {r[k]: r for r in rows if r[k] and c[r[k]] == 1}


def write(k, rows):
    with open("out/" + k + ".csv", "w") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def slope(v):
    groups = defaultdict(dict)
    for r in v:
        t = int(r["JD"])
        s = float(r["e_RV"] or "nan") * 1000
        if not (math.isfinite(s) and s > 0):
            continue
        g = groups[r["Instr"], r["Mask"]]
        g[t] = min(g.get(t, float("inf")), s)
    info = n = 0
    times = []
    unit = 0
    for g in groups.values():
        times.extend(g)
        n += len(g)
        t = np.array(list(g)) / 365.25
        w = 1 / np.square(list(g.values()))
        if len(t) < 2:
            continue
        z = t - np.average(t, weights=w)
        info += w @ z**2
        unit += np.sum((t - t.mean()) ** 2)
        assert np.isclose(
            (w * z) @ (3.7 * (t - t.min()) + 2) / (w @ z**2), 3.7, rtol=1.0e-6
        )
    if info <= 0:
        return None
    return dict(
        nraw=len(v),
        nused=n,
        offsets=len(groups),
        JDmin=min(times),
        JDmax=max(times),
        lever_r=unit**0.5,
        sigR=info**-0.5 / YEAR,
    )


def sky(b):
    def C(k, c):
        e = float(b["e_pmRA" + k])
        n = float(b["e_pmDE" + k])
        r = float(b[c])
        assert e > 0 and n > 0 and abs(r) < 1
        return np.array([[e * e, r * e * n], [r * e * n, n * n]])

    L = np.array(
        [
            (float(b["Epoch" + j + "gaia"]) - float(b["Epoch" + j + "hip"])) / 2
            for j in ("RA", "DE")
        ]
    )
    d = AU / YEAR**2 / float(b["plx"]) / L
    return L, np.outer(d, d) * (C("", "pmRApmDEcor") + C("hg", "pmRApmDEhg"))


def run():
    Path("out").mkdir(exist_ok=True)
    l = read("ledger")
    h = read("hg")
    a = read("axes")
    H = unique(h, "HIP")
    S = unique(h, "Gaia")
    A = unique(a, "hip")
    B = unique(a, "source_id")
    U = unique(l, "hip")
    V = unique(l, "source_id")
    G = unique(read("gcs"), "recno")
    D = unique(read("std"), "hip")
    W = defaultdict(list)
    for row in read("visits"):
        W[row["hip"]].append(row)
    flow = Counter()
    out = []
    diff = []
    audit = []
    for r in l:
        i = r["hip"]
        s = r["source_id"]
        g = G[r["recno"]]
        assert g["HIP"] == i
        steps = ["parent"]

        def check():
            if r["quality"] != "1":
                return
            steps.append("quality")
            if i not in U or s not in V or int(i) <= 0 or int(s) <= 0:
                return
            steps.append("unique")
            if i not in H or H[i] is not S.get(s):
                return
            steps.append("HGCA")
            if i not in A or A[i] is not B.get(s):
                return
            steps.append("axes")
            b = H[i]
            L, C = sky(b)
            ref = np.array([float(A[i][k]) for k in ("cee", "cen", "cnn")])
            diff.append(np.max(abs(C[np.triu_indices(2)] - ref)) / ref.max())
            if i not in D:
                return
            steps.append("standard")
            m = float(g["mass"] or "nan")
            M = float(g["VMAG"] or "nan")
            if not (0.8 <= m <= 1.3 and 3 <= M <= 6):
                return
            steps.append("stellar")
            p = float(b["plx"])
            if not (0 < float(b["e_plx"]) < p / 10):
                return
            steps.append("parallax")
            v = slope(W[i])
            if not v:
                return
            steps.append("dated")
            a0 = 3.828e26 / (1.98847e30 * 299792458) * 10 ** ((4.83 - M) / 2.5) / m
            out.append(
                dict(
                    hip=i,
                    source_id=s,
                    recno=r["recno"],
                    pc=1000 / p,
                    mass=m,
                    MV=M,
                    ceiling=a0,
                    ra=b["RA_ICRS"],
                    dec=b["DE_ICRS"],
                    muE=b["pmRA"],
                    muN=b["pmDE"],
                    vr=b["RV"],
                    LE=L[0],
                    LN=L[1],
                    cee=C[0, 0],
                    cen=C[0, 1],
                    cnn=C[1, 1],
                    **v,
                )
            )

        check()
        flow.update(steps)
        audit.append(dict(**r, last=steps[-1]))
    out.sort(key=lambda r: (r["pc"], int(r["hip"])))
    sample = out[:300]
    assert max(diff) < 1e-12 and len(sample) == 300
    assert all(len(unique(sample, key)) == 300 for key in ("hip", "source_id", "recno"))
    flow["selected"] = len(sample)
    write("flow", [dict(stage=k, n=v) for k, v in flow.items()])
    write("eligible", out)
    write("stars", sample)
    write("audit", audit)
    print(flow, "axis covariance max relative to largest element", len(diff), max(diff))
    print("missing vr", sum(not r["vr"] for r in sample))
    for k in ["pc", "ceiling", "LE", "LN", "nraw", "nused", "lever_r", "sigR"]:
        print(k, np.percentile([r[k] for r in sample], [0, 50, 100]))
    print("times", sum(r["nused"] for r in sample))


if __name__ == "__main__":
    run()
