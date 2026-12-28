"""Numerical and post-plan diagnostics, evaluated on the frozen lists."""

from common import *
from simulate import visits
from contrasts import diff, crossing
from collections import defaultdict
import json

z = dict(np.load("scenario_cache.npz"))
rs = visits()
groups = defaultdict(list)
for r in rs:
    if r["trial"] == "0":
        groups[r["split"], r["mode"], r["policy"]].append(r)


def q(x):
    return [float(v) for v in np.quantile(x, [0.16, 0.5, 0.84])] if len(x) else []


def rates(rs, a, l, penalty=False):
    ix = np.searchsorted(z["ids"], [int(r["source_id"]) for r in rs])
    el = np.array([0.5 * (float(r["track_el"]) + float(r["end_el"])) for r in rs])
    sefd = (
        z["sefd"] * (1 + 0.1 * (1 / np.sin(np.radians(el)) - 1))
        if penalty
        else z["sefd"]
    )
    x = (
        survival(limit(sefd) * z["d"][:, ix] ** 2, a, l, z["hi"])
        * 0.5485
        * 0.9264
        * 1e-6
        / 24
    )
    return x.sum(1), (x * z["P"][:, ix]).sum(1)


def diagnose(split, a, l, kind):
    c = groups[split, "route", "C"]
    h = {}
    for p in "ABC":
        v = groups[split, "route", p]
        if kind == "minusWolf":
            v = [r for r in v if r["source_id"] != "3864972938605115520"]
        if kind == "truncate":
            v = [
                r
                for r in v
                if int(r["seq"]) <= sum(t["block"] == r["block"] for t in c)
            ]
        h[p] = rates(v, a, l, kind == "airmass")
    ret = {}
    for p in "AB":
        summary, roots = crossing(h[p], h["C"])
        ret[p] = {
            k: (None if isinstance(v, float) and not np.isfinite(v) else v)
            for k, v in summary.items()
        }
    return ret


def geometry():
    g = catalog()
    ref = {
        int(r["source_id"]): r
        for r in rows("etz_light_time_table")
        if r["sample"] == "KF21"
    }
    ids = np.flatnonzero(g.kf)
    idx = np.array(
        [
            i
            for i in ids
            if ref[g.ids[i]]["KF_tapp_in"]
            and ref[g.ids[i]]["KF_tapp_out"]
            and np.isfinite(float(ref[g.ids[i]]["KF_tapp_in"]))
            and np.isfinite(float(ref[g.ids[i]]["KF_tapp_out"]))
        ]
    )
    rv = np.array([float(ref[g.ids[i]]["rv_kms"] or "nan") for i in idx])
    rv = np.nan_to_num(rv)
    inside = np.array(
        [
            float(ref[g.ids[i]]["KF_tapp_in"])
            < 2027.5
            < float(ref[g.ids[i]]["KF_tapp_out"])
            for i in idx
        ]
    )
    u, t = directions(g, idx, g.d[idx], g.pmra[idx], g.pmdec[idx], rv, 2027.5)
    agree = inside == member(u, t, True)
    assert agree.mean() > 0.98
    wolf = ref[3864972938605115520]
    assert (
        abs(
            float(wolf["KF_te_in"])
            + float(wolf["KF_tapp_in"])
            - 2 * float(wolf["KF_tau_in"])
        )
        < 0.11
    )
    # Compare complete 2016 latitude, current vs retarded Earth emission pole, and delay terms.
    u, t = directions(g, slice(None), g.d, g.pmra, g.pmdec, g.rv, 2027.5)
    present = member(u, np.full(len(t), 2027.5))
    prompt = member(u, t)
    assert abs(limit(12.4) / (4 * np.pi * 3.085677581491367e16**2 * 1e-26) - 8.5) < 0.06
    assert abs(limit(8.2) / (4 * np.pi * 3.085677581491367e16**2 * 1e-26) - 5.6) < 0.06
    return dict(
        n_finite=len(idx),
        n_agree=int(agree.sum()),
        current=int(present.sum()),
        prompt=int(prompt.sum()),
        changed_prompt=int((present != prompt).sum()),
        wolf_light_yr=float(g.d[g.ids == 3864972938605115520][0] * LT),
    )


results = {"geometry": geometry()}
for split in ("test", "dev"):
    for a, l in [(1, 1e11), (2, 1e9), (1, 1e12)]:
        for kind in ("base", "minusWolf", "truncate", "airmass"):
            results[f"{split}_{a}_{l:g}_{kind}"] = diagnose(split, a, l, kind)
        flat = groups[split, "flat", "C"]
        direct = groups[split, "route", "C"]
        for p in "AB":
            diffs = []
            for m, near in [("flat", flat), ("route", direct)]:
                u, v = rates(groups[split, m, p], a, l)
                x, y = rates(near, a, l)
                diffs.append((u, v, x, y))
            for r in (0, 0.42, 1, 10, 33, 100):
                f, d = [diff(u + r * v, x + r * y) for u, v, x, y in diffs]
                results[f"{split}_{a}_{l:g}_{p}_{r}"] = dict(
                    n=len(f),
                    flat_ties=int((f == 0).sum()),
                    route_ties=int((d == 0).sum()),
                    neg_to_pos=float(((f < 0) & (d > 0)).mean()),
                    pos_to_neg=float(((f > 0) & (d < 0)).mean()),
                )
for split in ("dev", "test"):
    for p in "ABCD":
        v = groups[split, "route", p]
        ranks = [int(r["rank"]) for r in v]
        results[f"{split}_{p}"] = dict(
            rank=q(ranks),
            max=max(ranks),
            inside_first_N=sum(x <= len(v) for x in ranks),
            n=len(v),
        )
(out / "diagnostics.json").write_text(json.dumps(results, indent=2) + "\n")
