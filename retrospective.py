"""Composition and paired sensitivity on the full fixed partition series."""

from common import *
from contrasts import quant, crossing, clean, diff
from partitions import WOLF
from collections import defaultdict, Counter


def read(name):
    return list(csv.DictReader(open(out / (name + ".csv"))))


def extend(z, rs):
    ids = np.setdiff1d([int(r["source_id"]) for r in rs], z["ids"])
    if len(ids) == 0:
        return
    g = catalog()
    ix = np.searchsorted(g.ids, ids)
    assert np.array_equal(g.ids[ix], ids)
    rng = np.random.default_rng(28281)
    d = 1000 / rng.normal(
        g.parallax[ix], g.parallax_error[ix], (len(z["hi"]), len(ids))
    )
    assert np.all(d > 0)
    ma = rng.normal(g.pmra[ix], g.pmra_error[ix], d.shape)
    mb = rng.normal(g.pmdec[ix], g.pmdec_error[ix], d.shape)
    rv = rng.normal(g.rv[ix], g.rve[ix], d.shape)
    P = np.zeros_like(d)
    for j in range(0, len(d), 8):
        sl = slice(j, j + 8)
        delays = z["cap"][sl, :, None] ** ((np.arange(64) + 0.5) / 64)
        u, t = directions(g, ix, d[sl], ma[sl], mb[sl], rv[sl], 2027.5, delays)
        P[sl] = member(u, t).mean(axis=-1)
    z["ids"] = np.r_[z["ids"], ids]
    z["d"] = np.column_stack((z["d"], d))
    z["P"] = np.column_stack((z["P"], P))
    print("Additional source draws", len(ids))


def prior_overlap():
    stars = {r["source_id"]: r for r in rows("all")}
    stars.update(
        {
            r["source_id"]: r
            for r in rows("sample_compact")
            if r["sample"] == "KF21"
            and float(r["parallax"]) / float(r["parallax_error"]) >= 5
        }
    )
    groups = defaultdict(list)
    for r in read("catalog") + read("excluded"):
        if r["group"]:
            groups[r["group"]].append(r["source_id"])
    depths = {
        k: np.ptp([1000 / float(stars[i]["parallax"]) for i in v])
        for k, v in groups.items()
    }
    wolfgroup = next(k for k, v in groups.items() if str(WOLF) in v)
    summary = dict(
        groups=len(groups),
        depth_gt1=sum(int(x > 1) for x in depths.values()),
        wolf_group=wolfgroup,
        wolf_distances={
            i: 1000 / float(stars[i]["parallax"]) for i in groups[wolfgroup]
        },
    )
    for key, name in [("67", "schedules_full"), ("466", "targets")]:
        ids = {r["source_id"] for r in rows(name)}
        summary[key] = {
            p: sum(r["source_id"] in ids for r in read("holdout") if r["policy"] == p)
            for p in "ABCD"
        }
    import json

    (out / "overlap.json").write_text(json.dumps(summary, indent=2) + "\n")


def run():
    prior_overlap()
    z = dict(np.load("scenario_cache.npz"))
    rs = read("retro_visits")
    extend(z, rs)
    idmap = {i: j for j, i in enumerate(z["ids"])}
    v = defaultdict(list)
    for r in rs + read("visits"):
        if r["policy"] in "ABC" and r["mode"] in ["route", "flat"]:
            v[int(r["trial"]), r["split"], r["mode"], r["policy"]].append(
                idmap[int(r["source_id"])]
            )
    wolf = idmap[WOLF]
    cross = []
    paired = []
    summary = []
    for a, l, r in [(1, 1e11, 0.42), (2, 1e9, 33)]:
        W = (
            survival(limit(z["sefd"]) * z["d"] ** 2, a, l, z["hi"])
            * (0.58 - 0.1412)
            / 0.8
            * 0.9264
            * 0.1
            * 0.001
            / 24
        )
        X = W * 0.01
        Y = W * z["P"] * 0.01
        for c in read("composition"):
            j = int(c["trial"])
            sp = c["split"]
            info = dict(trial=j, split=sp, alpha=a, floor_W=int(l), Wolf=int(c["Wolf"]))
            roots = {}
            deltas = {}
            components = {}
            for mode in ("route", "flat"):
                h = {}
                descr = {}
                for p in "ABC":
                    ix = v[j, sp, mode, p]
                    assert len(ix) == len(set(ix)) > 0
                    h[p] = X[:, ix].sum(1), Y[:, ix].sum(1)
                    descr[p + "_n"] = len(ix)
                    descr[p + "_Wolf"] = int(wolf in ix)
                    frac = np.divide(
                        Y[:, wolf] if wolf in ix else 0,
                        h[p][1],
                        out=np.zeros(len(Y)),
                        where=h[p][1] > 0,
                    )
                    descr.update(quant(frac, p + "_Wolf_fraction_"))
                m, roots[mode] = crossing(h["B"], h["C"])
                cross.append(dict(**info, mode=mode, **descr, **m))
                for ratio in [0, r]:
                    x, y = [h[p][0] + ratio * h[p][1] for p in ("B", "C")]
                    components[mode, ratio] = (x, y)
                    deltas[mode, ratio] = diff(x, y)
            p = roots["route"]
            q = roots["flat"]
            valid = np.isfinite(p) & np.isfinite(q)
            data = dict(
                **info,
                n_draws=len(p),
                paired=int(valid.sum()),
                route_only=int((np.isfinite(p) & ~np.isfinite(q)).sum()),
                flat_only=int((np.isfinite(q) & ~np.isfinite(p)).sum()),
                neither=int((~np.isfinite(p) & ~np.isfinite(q)).sum()),
                **quant(p[valid] / q[valid] - 1, "relative_"),
                **quant(p[valid] - q[valid], "difference_"),
            )
            for ratio in [0, r]:
                x = deltas["route", ratio]
                y = deltas["flat", ratio]
                delta = clean(
                    x - y, *components["route", ratio], *components["flat", ratio]
                )
                paired.append(
                    dict(
                        **data,
                        r=ratio,
                        **quant(x, "route_BC_"),
                        **quant(y, "flat_BC_"),
                        **quant(delta, "change_BC_"),
                        to_B=int(((x > 0) & (y < 0)).sum()),
                        to_C=int(((x < 0) & (y > 0)).sum()),
                        route_tie=int((x == 0).sum()),
                        flat_tie=int((y == 0).sum()),
                    )
                )
        for sp in ("test", "dev"):
            for w in ("all", 0, 1):

                def chosen(x):
                    return (
                        x["split"] == sp
                        and x["alpha"] == a
                        and 1 <= x["trial"] <= 12
                        and (w == "all" or x["Wolf"] == w)
                    )

                pairs = [x for x in paired if chosen(x) and x["r"] == r]

                def med(rows, key):
                    return np.array([x[key] for x in rows if np.isfinite(x[key])])

                shifts = med(pairs, "relative_p50")
                s = dict(
                    split=sp,
                    alpha=a,
                    Wolf=w,
                    splits=len(pairs),
                    pairs_with_shift=len(shifts),
                    **quant(shifts, "shift_"),
                    **quant(med(pairs, "change_BC_p50"), "change_BC_"),
                    paired_draws=sum(x["paired"] for x in pairs),
                    draws=len(pairs) * len(X),
                )
                for mode in ("route", "flat"):
                    group = [x for x in cross if chosen(x) and x["mode"] == mode]
                    vals = med(group, "attain_p50")
                    s.update(
                        {
                            mode + "_splits_with_root": len(vals),
                            mode
                            + "_no_forward": sum(
                                x["draws"] - x["n_forward_switch"] for x in group
                            ),
                            mode + "_above999": sum(x["n_above"] for x in group),
                            mode
                            + "_no_algebraic": sum(
                                x["draws"] - x["n_algebraic"] for x in group
                            ),
                            mode + "_none_either": sum(x["n_no_switch"] for x in group),
                            **quant(vals, mode + "_"),
                        }
                    )
                summary.append(s)
    write("retro_crossings", cross)
    write("retro_paired", paired)
    write("retro_summary", summary)


if __name__ == "__main__":
    run()
