from common import *
from datetime import datetime, timedelta
from astropy.time import Time

dates = "2027-03-15 2027-04-30 2027-06-15 2027-07-31 2027-09-15 2027-10-31 2028-01-15 2028-02-29".split()
lat = np.radians(38 + 25 / 60 + 59.236 / 3600)
lon = -np.radians(79 + 50 / 60 + 23.406 / 3600)


def utc(b, t):
    return (
        datetime.fromisoformat(dates[b] + "T03:00:00") + timedelta(seconds=int(t))
    ).isoformat() + "Z"


class Sky:
    def __init__(self, b, g):
        t = Time(utc(b, 0))
        self.era = erfa.era00(t.jd1, t.jd2) + lon
        u, _ = directions(g, slice(None), g.d, g.pmra, g.pmdec, g.rv, t.jyear)
        a, d = erfa.c2s(u)
        self.ra = np.degrees(a) % 360
        self.dec = np.degrees(d)
        astrom, _ = erfa.apci13(t.tt.jd1, t.tt.jd2)
        r, c = erfa.atciqz(a, d, astrom)
        self.h = self.era - r
        self.cd = np.cos(c)
        self.sd = np.sin(c)
        self.azspeed = (17 if b >= 6 else 35) / 60

    def pos(self, i, t):
        h = self.h[i] + t * 7.292115146707e-5
        x = self.cd[i] * np.cos(h)
        el = np.arcsin(np.sin(lat) * self.sd[i] + np.cos(lat) * x)
        az = np.arctan2(
            -self.cd[i] * np.sin(h), np.cos(lat) * self.sd[i] - np.sin(lat) * x
        )
        return np.degrees(az) % 360, np.degrees(el)


def axis(dx, v):
    a = 0.045
    return np.where(dx < v * v / a, 2 * np.sqrt(dx / a), dx / v + v / a)


def options(s, ix, t, az, el, flat):
    # Solve to whole seconds. A small allowance covers tracking velocity changes.
    move = np.full(len(ix), 35 if flat else 10)
    for it in range(10):
        a, e = s.pos(ix, t + move)
        aa = a + 360 * np.rint((az - a) / 360)
        aa = np.where(aa > 443, aa - 360, np.where(aa < -83, aa + 360, aa))
        req = np.maximum(
            10,
            np.ceil(
                2
                + np.maximum(axis(abs(aa - az), s.azspeed), axis(abs(e - el), 17 / 60))
            ),
        ).astype(int)
        if flat or (req <= move).all():
            break
        move = np.maximum(req, move)
    valid = (move + 325 + t <= 10800) & ((req <= move) | flat)
    # samples at 0, 162 and 325 s. 0.4 degree elevation guard, 2.1 azimuth.
    for dt in (0, 162, 325):
        a1, e1 = s.pos(ix, t + move + dt)
        a1 += 360 * np.rint((aa - a1) / 360)
        valid &= (a1 >= -82.8) & (a1 <= 442.8) & (e1 >= 15.4) & (e1 <= 79.6)
    return valid, move, aa, e, a1, e1, req


def choose(s, order, t, az, el, flat, width):
    # Extend prefix until the best of the first width eligible candidates is known.
    for n in (24, 120, len(order)):
        i = order[:n]
        if not len(i):
            return None
        ok, move, aa, e, a1, e1, req = options(s, i, t, az, el, flat)
        k = np.flatnonzero(ok)[:width]
        if len(k) >= width or n >= len(order):
            if not len(k):
                return None
            j = k[np.argmin(move[k])]
            return i[j], move[j], aa[j], e[j], a1[j], e1[j], req[j]


def route(g, skies, order, split, mode, policy, trial=0, template=None):
    flat = mode == "flat"
    used = np.zeros(len(g.ids), bool)
    ranks = np.zeros(len(g.ids), int)
    ranks[order] = np.arange(1, len(order) + 1)
    bins = np.floor(g.dec / 10).astype(int)
    bybin = {j: order[bins[order] == j] for j in np.unique(bins[order])}
    visits = []
    for b, s in enumerate(skies):
        t, az, el = 1200, 180.0, 45.0
        if template is not None:
            targets = [x["decbin"] for x in template if x["block"] == b]
            keys, cnt = np.unique(targets, return_counts=True)
            weight = cnt / cnt.sum()
            obs = np.zeros(len(keys), int)
        seq = 0
        while t + 335 <= 10800:
            pick = None
            if template is None:
                pick = choose(
                    s,
                    order[~used[order]],
                    t,
                    az,
                    el,
                    flat,
                    1 if mode == "strict" else 8,
                )
            else:
                for pos in np.argsort(obs - (seq + 1) * weight, kind="stable"):
                    q = bybin.get(keys[pos], np.array([], int))
                    pick = choose(s, q[~used[q]], t, az, el, flat, 8)
                    if pick:
                        obs[pos] += 1
                        break
            if pick is None:
                break
            i, m, a, e, a1, e1, req = pick
            used[i] = True
            seq += 1
            visits.append(
                dict(
                    split=split,
                    mode=mode,
                    policy=policy,
                    trial=trial,
                    block=b,
                    seq=seq,
                    source_id=g.ids[i],
                    group=g.group[i],
                    rank=ranks[i],
                    decbin=bins[i],
                    move_utc=utc(b, t),
                    track_utc=utc(b, t + m),
                    start_utc=utc(b, t + m + 25),
                    stop_utc=utc(b, t + m + 325),
                    change_s=m + 25,
                    required_s=req + 25,
                    ra_deg=round(s.ra[i], 8),
                    dec_deg=round(s.dec[i], 8),
                    from_az=round(az, 6),
                    from_el=round(el, 6),
                    track_az=round(a, 6),
                    track_el=round(e, 6),
                    end_az=round(a1, 6),
                    end_el=round(e1, 6),
                )
            )
            t += m + 325
            az, el = a1, e1
    return visits


def main(wide):
    g = catalog(wide)
    A, P = nominal(g)
    score = P * survival(limit() * g.d**2, 1, 1e11, 1e16)
    skies = [Sky(b, g) for b in range(8)]
    pre = "wide_" if wide else ""
    visits = []
    info = []
    for split in ["dev", "test"]:
        if wide and split == "dev":
            continue
        near = np.lexsort((g.ids, g.d))
        near = near[g.split[near] == split]
        reply = near[np.argsort(-score[near], kind="stable")]
        lists = dict(A=near[A[near]], B=reply[score[reply] > 0], C=near)
        pool = near[g.ids[near] % 101 == 0]
        print(pre, split, {k: len(v) for k, v in lists.items()}, len(pool), flush=True)
        for mode in (["route"] if wide else ["route", "flat", "strict"]):
            for policy, order in lists.items():
                points = route(g, skies, order, split, mode, policy)
                if policy == "B":
                    template = points
                visits.extend(points)
                print(split, mode, policy, len(points), flush=True)
            if mode != "strict" and not wide:
                for trial in range(32):
                    perm = np.random.default_rng(28100 + trial).permutation(pool)
                    visits.extend(
                        route(g, skies, perm, split, mode, "D", trial, template)
                    )
        for i in near:
            info.append(
                dict(
                    source_id=g.ids[i],
                    group=g.group[i],
                    members=g.n[i],
                    split=split,
                    KF=int(g.kf[i]),
                    dist_pc=round(g.d[i], 7),
                    current=int(A[i]),
                    probability=P[i],
                    score=round(score[i], 10),
                    random_pool=int(g.ids[i] % 101 == 0),
                    accessible_somewhere=int(
                        any(
                            np.any((el >= 15.4) & (el <= 79.6))
                            for el in [
                                s.pos(i, np.arange(1200, 10801, 300))[1] for s in skies
                            ]
                        )
                    ),
                )
            )
    write(pre + "catalog", info)
    write(pre + "visits", visits)


if __name__ == "__main__":
    main(False)
    main(True)
