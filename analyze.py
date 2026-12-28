from common import *
from simulate import visits, N
from collections import Counter, defaultdict
from itertools import product
from contrasts import diff, clean, crossing, winners

z = dict(np.load("scenario_cache.npz"))
ids = z["ids"]
trial = np.arange(N) % 32
draw = np.arange(N)
samples = np.random.default_rng(28002).integers(N, size=(500, N))
groups = defaultdict(list)
for r in visits():
    groups[r["split"], r["mode"], r["policy"], int(r["trial"])].append(r)


def subset(rs):
    return np.searchsorted(ids, [int(r["source_id"]) for r in rs])


def align(a, b):
    def group(rs):
        d = defaultdict(list)
        for r in rs:
            d[r["block"], r["decbin"]].append(r)
        return d

    x, y = group(a), group(b)
    common = sorted(set(x) & set(y))
    return [
        [r for k in common for r in w[k][: min(len(x[k]), len(y[k]))]] for w in [x, y]
    ]


def quant(x, prefix=""):
    q = np.quantile(x, [0.16, 0.5, 0.84]) if len(x) else [np.nan] * 3
    return {prefix + k: float(v) for k, v in zip(("p16", "p50", "p84"), q)}


def tv(x, y, joint=False):
    a = Counter((r["block"], r["decbin"]) if joint else r["decbin"] for r in x)
    b = Counter((r["block"], r["decbin"]) if joint else r["decbin"] for r in y)
    return sum(abs(a[k] / len(x) - b[k] / len(y)) for k in a.keys() | b.keys()) / 2


def schedules():
    bymode = defaultdict(dict)
    match = []
    stats = []
    keep = []
    for (split, m, p, j), rs in groups.items():
        ref = groups[split, m, "B", 0]
        dest = bymode[split, m]
        if p != "D":
            dest[p] = subset(rs)
        else:
            x, y = align(ref, rs)
            assert tv(x, y) == 0
            match.append(
                dict(
                    split=split,
                    mode=m,
                    trial=j,
                    nB=len(ref),
                    nD=len(rs),
                    tv=tv(ref, rs),
                    joint_tv=tv(ref, rs, True),
                    n_each_matched=len(x),
                )
            )
            for key, rr in [("D", rs), ("Bm", x), ("Dm", y)]:
                dest.setdefault(key, []).append(subset(rr))
            for key, rr in [("Bm", x), ("Dm", y)]:
                keep.append(
                    dict(
                        split=split,
                        mode=m,
                        trial=j,
                        policy=key,
                        source_ids=" ".join(r["source_id"] for r in rr),
                    )
                )
        ni = len(rs)
        req = sum(int(r["required_s"]) for r in rs)
        changes = sum(int(r["change_s"]) for r in rs)
        stats.append(
            dict(
                split=split,
                mode=m,
                policy=p,
                trial=j,
                visits=ni,
                setup_s=9600,
                on_s=ni * 300,
                change_s=changes,
                idle_s=76800 - ni * 300 - changes,
                required_change_s=req,
                short_moves=sum(int(r["required_s"]) > int(r["change_s"]) for r in rs),
                shared_with_B=len(
                    set(r["group"] for r in rs) & set(r["group"] for r in ref)
                ),
            )
        )
    write("resources", stats)
    write("matching", match)
    write("exact_pairs", keep)
    return bymode


s = schedules()
rates = []
cross = []
mc = []
rand = []
overlap = []


def sums(x, selection):
    if isinstance(selection, list):
        return np.array([x[:, idx].sum(axis=1) for idx in selection])
    return x[:, selection].sum(axis=1)


def comparison(label, base, other, info):
    summary, root = crossing(base, other)
    cross.append(dict(**info, pair=label, **summary))
    return root


def record(info, metric, x):
    rates.append(
        dict(
            **info,
            metric=metric,
            **quant(x),
            positive=np.mean(x > 0),
            tie=np.mean(x == 0),
            negative=np.mean(x < 0),
            draws=len(x),
        )
    )


def cell(split, alpha, floor, stress):
    sefd = z["sefd"]
    t = 300
    recovery = 0.9264
    P = z["P"]
    duty = 0.1
    beam = 0.01
    if stress == "292s":
        t = 292
    if stress == "clean":
        recovery = 1.0
    if stress == "SEFD8":
        sefd = 8.2
    if stress == "SEFD12":
        sefd = 12.4
    if stress == "drift":
        sefd = sefd * 146.3 / 5.6
    if stress in ["fixed", "noisy", "fine"]:
        P = z[stress]
    if stress == "directed":
        beam = 1.0
    if stress == "lowduty":
        duty = 0.01
    W = (
        survival(limit(sefd, t) * z["d"] ** 2, alpha, floor, z["hi"])
        * (0.58 - 0.1412)
        / 0.8
        * recovery
        * duty
        * 0.001
        / 24
    )
    X = W * 0.01
    Y = W * P * beam
    model = dict(split=split, alpha=alpha, floor_W=int(floor), stress=stress)
    roots = {}
    totals = {}
    for (sp, m), lists in s.items():
        if sp != split:
            continue
        info = dict(**model, mode=m)
        totals[m] = {}
        for key, sel in lists.items():
            if stress == "fine" and key not in ["A", "B", "C"]:
                continue
            u, v = sums(X, sel), sums(Y, sel)
            if u.ndim == 2:
                if stress == "base" and key == "D":
                    for j in range(32):
                        rand.append(
                            dict(
                                **info,
                                trial=j,
                                **quant(u[j], "null_"),
                                **quant(v[j], "reply_"),
                            )
                        )
                u, v = u[trial, draw], v[trial, draw]
            totals[m][key] = (u, v)
        h = totals[m]
        for a, b in [("B", "C"), ("A", "C"), ("B", "A"), ("D", "C"), ("Bm", "Dm")]:
            if a in h:
                roots[m, a + b] = comparison(a + "-" + b, h[a], h[b], info)
    for r in [0, 0.42, 1, 10, 33, 100, "reply"]:
        values = {}
        for m, h in totals.items():
            info = dict(**model, mode=m, r=r)
            val = {k: v if r == "reply" else u + r * v for k, (u, v) in h.items()}
            values[m] = val
            for k, y in val.items():
                record(info, k, y)
            for a, b in [
                ("A", "C"),
                ("B", "C"),
                ("B", "A"),
                ("D", "C"),
                ("B", "D"),
                ("Bm", "Dm"),
            ]:
                if a in val and b in val:
                    record(info, a + "-" + b, diff(val[a], val[b]))
            if "D" in val:
                tied, shares = winners(np.stack([val[k] for k in "ABCD"]))
                for j, k in enumerate("ABCD"):
                    overlap.append(
                        dict(
                            **info,
                            policy=k,
                            winner_fraction=shares[j].mean(),
                            sole_win=np.mean(tied[j] & (tied.sum(axis=0) == 1)),
                            joint_top=np.mean(tied[j] & (tied.sum(axis=0) > 1)),
                            draws=N,
                        )
                    )
        for alt in ("flat", "strict"):
            for k in sorted(values["route"].keys() & values[alt].keys()):
                record(
                    dict(**model, mode="route-" + alt, r=r),
                    k,
                    diff(values["route"][k], values[alt][k]),
                )
            record(
                dict(**model, mode="route-" + alt, r=r),
                "B-C",
                clean(
                    (values["route"]["B"] - values["route"]["C"])
                    - (values[alt]["B"] - values[alt]["C"]),
                    values["route"]["B"],
                    values["route"]["C"],
                    values[alt]["B"],
                    values[alt]["C"],
                ),
            )
    f = roots["flat", "BC"]
    p = roots["route", "BC"]
    a = roots["strict", "BC"]
    for label, q in [("flat", f), ("strict", a)]:
        rel = p / q - 1
        valid = np.isfinite(rel)
        if valid.any():
            resamples = rel[samples]
            drawmed = np.nanmedian(
                resamples[np.isfinite(resamples).any(axis=1)], axis=1
            )
            lo, hi = np.nanquantile(drawmed, [0.025, 0.975])
        else:
            lo = hi = np.nan
        mc.append(
            dict(
                **model,
                against=label,
                n=int(valid.sum()),
                draws=N,
                excluded=int((~valid).sum()),
                route_only=int((np.isfinite(p) & ~np.isfinite(q)).sum()),
                other_only=int((np.isfinite(q) & ~np.isfinite(p)).sum()),
                neither=int((~np.isfinite(p) & ~np.isfinite(q)).sum()),
                **quant(rel[valid], "relative_"),
                **quant((p - q)[valid], "difference_"),
                bootstrap_valid=len(drawmed) if valid.any() else 0,
                mc025=lo,
                mc975=hi,
                frac_abs_gt10=np.mean(abs(rel[valid]) > 0.1) if valid.any() else np.nan,
            )
        )


for split in ("test", "dev"):
    for a, l in product([1, 1.5, 2], [1e9, 1e11, 1e12]):
        cell(split, a, l, "base")
    for a, l in [(1, 1e11), (2, 1e9)]:
        for stress in [
            "SEFD8",
            "SEFD12",
            "292s",
            "clean",
            "drift",
            "directed",
            "lowduty",
            "fixed",
            "noisy",
            "fine",
        ]:
            cell(split, a, l, stress)
write("rates", rates)
write("crossings", cross)
write("shift", mc)
write("random", rand)
write("wins", overlap)
