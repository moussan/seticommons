"""Independent table audit. Does not import scheduler or geometry module."""

from pathlib import Path
import numpy as np, csv, warnings, json
from collections import defaultdict, Counter
from datetime import datetime
import astropy.units as u
from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_sun, erfa_astrom
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
iers.conf.iers_degraded_accuracy = "warn"
site = EarthLocation.from_geodetic("-79d50m23.406s", "38d25m59.236s", 807.43 * u.m)
nights = [
    "2027-03-15",
    "2027-04-30",
    "2027-06-15",
    "2027-07-31",
    "2027-09-15",
    "2027-10-31",
    "2028-01-15",
    "2028-02-29",
]


def read(p):
    return list(csv.DictReader(open(p)))


def dt(s):
    return datetime.fromisoformat(s)


def traverse(x, cap):
    a = 0.045
    r = min(cap, (abs(x) * a) ** 0.5)
    return 0 if not r else 2 * r / a + max(0, abs(x) - r * r / a) / r


def audit(pre):
    rs = read("results/" + pre + "visits.csv")
    idmap = {
        r["source_id"]: r
        for r in read("results/" + ("" if pre == "retro_" else pre) + "catalog.csv")
    }
    stars = {r["source_id"]: r for r in read("data/all.csv")}
    stars.update(
        {
            r["source_id"]: r
            for r in read("data/sample_compact.csv")
            if r["sample"] == "KF21"
        }
    )
    blocks = defaultdict(list)
    seen = defaultdict(set)
    for r in rs:
        key = tuple(r[k] for k in ("split", "mode", "policy", "trial"))
        g = r["group"]
        star = idmap[r["source_id"]]
        expected = star["split"]
        if pre == "retro_":
            import hashlib

            j = int(r["trial"])
            if j == 13:
                if r["source_id"] == "3864972938605115520":
                    expected = "test"
            else:
                h = hashlib.sha256(f"etz28-recheck:{j}:{g}".encode()).hexdigest()
                expected = "dev" if int(h[:16], 16) % 3 == 0 else "test"
        assert expected == r["split"] and star["group"] == g and g not in seen[key]
        if r["policy"] == "D":
            assert int(r["source_id"]) % 101 == 0
        if r["policy"] == "A":
            assert star["current"] == "1"
        if r["policy"] == "B":
            assert float(star["probability"]) > 0
        seen[key].add(g)
        blocks[key + (int(r["block"]),)].append(r)
    assert len(blocks) == 8 * len(seen)
    results = []
    for key, v in blocks.items():
        split, mode, pol, trial, b = key
        begin = dt(nights[b] + "T03:00:00Z")
        clock = 1200
        az, el = 180.0, 45.0
        needed = bad = 0
        for seq, r in enumerate(v, 1):
            move, track, start, stop = [
                (dt(r[k + "_utc"]) - begin).total_seconds()
                for k in ("move", "track", "start", "stop")
            ]
            assert (
                seq == int(r["seq"])
                and move == clock
                and stop - start == 300
                and start - track == 25
            )
            assert start - move == int(r["change_s"]) and stop <= 10800
            assert float(r["from_az"]) == az and float(r["from_el"]) == el
            dx, dy = float(r["track_az"]) - az, float(r["track_el"]) - el
            # Monotonic axis ramps with cruise then braking. Extra 2 s for rate matching.
            cost = max(
                35,
                27
                + np.ceil(
                    max(
                        traverse(dx, (17 if b >= 6 else 35) / 60), traverse(dy, 17 / 60)
                    )
                ),
            )
            assert abs(cost - int(r["required_s"])) <= 1
            if mode == "flat":
                assert start - move == 60
            else:
                assert cost <= start - move
            needed += cost
            bad += int(cost > start - move)
            az, el = float(r["end_az"]), float(r["end_el"])
            clock = stop
        results.append(
            dict(
                split=split,
                mode=mode,
                policy=pol,
                trial=trial,
                block=b,
                visits=len(v),
                setup_s=1200,
                on_s=300 * len(v),
                change_s=int(clock - 1200 - 300 * len(v)),
                idle_s=int(10800 - clock),
                required_at_listed_times_s=int(needed),
                short_moves=bad,
            )
        )

    # Reconstruct each ICRS coordinate directly from catalog and PM, independent linear tangent drift.
    def col(k):
        return np.array([float(r[k]) for r in rs])

    def src(k):
        return np.array([float(stars[r["source_id"]][k]) for r in rs])

    years = Time([r["track_utc"] for r in rs]).jyear - 2016
    ra = src("ra") + years * src("pmra") / 3.6e6 / np.cos(np.radians(src("dec")))
    dec = src("dec") + years * src("pmdec") / 3.6e6
    dr = (
        SkyCoord(ra * u.deg, dec * u.deg)
        .separation(SkyCoord(col("ra_deg") * u.deg, col("dec_deg") * u.deg))
        .arcsec
    )
    assert dr.max() < 1
    maxerr = 0.0
    low = 90.0
    high = -90.0
    amin = 450.0
    amax = -90.0
    maxrate = 0.0
    # Independent Astropy AltAz with bundled Earth orientation and zero pressure.
    for b, night in enumerate(nights):
        grid = Time(night + "T03:00:00") + np.arange(0, 10801, 60) * u.s
        sun = (
            get_sun(grid).transform_to(AltAz(obstime=grid, location=site)).alt.deg.max()
        )
        assert sun < -0.2
        for r in results:
            if r["block"] == b:
                r["sun_max_deg"] = round(sun, 4)
        ix = np.flatnonzero(col("block") == b)
        time = (
            Time([rs[i]["track_utc"] for i in ix])[:, None]
            + np.arange(0, 326, 13) * u.s
        )
        obj = SkyCoord(ra[ix, None] * u.deg, dec[ix, None] * u.deg)
        with erfa_astrom.erfa_astrom.set(erfa_astrom.ErfaAstromInterpolator(120 * u.s)):
            altaz = obj.transform_to(AltAz(obstime=time, location=site))
        alt = altaz.alt.deg
        az = altaz.az.deg
        az += 360 * np.rint((col("track_az")[ix, None] - az) / 360)
        low = min(low, alt.min())
        high = max(high, alt.max())
        amin = min(amin, az.min())
        amax = max(amax, az.max())
        maxrate = max(maxrate, np.max(abs(np.diff(az, axis=1))) / 13)
        for k, pos in [("track", 0), ("end", -1)]:
            maxerr = max(
                maxerr,
                np.max(abs(az[:, pos] - col(k + "_az")[ix])),
                np.max(abs(alt[:, pos] - col(k + "_el")[ix])),
            )
    assert (
        low > 15.04
        and high < 79.96
        and amin > -84.8
        and amax < 444.8
        and maxrate < 0.03
        and maxerr < 0.1
    )
    with open("results/" + pre + "blocks.csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    return dict(
        schedules=len(seen),
        visits=len(rs),
        min_el=low,
        max_el=high,
        min_az=amin,
        max_az=amax,
        max_azrate_deg_s=maxrate,
        max_axis_difference_deg=maxerr,
        max_coord_difference_arcsec=dr.max(),
        max_sun_alt_deg=max(r["sun_max_deg"] for r in results),
        short_flat=sum(r["short_moves"] for r in results),
    )


if __name__ == "__main__":
    data = {pre or "primary": audit(pre) for pre in ("", "wide_", "retro_")}
    print(data)
    Path("results/audit.json").write_text(json.dumps(data, indent=2) + "\n")
