"""Regression tests on delivered summaries and independent checks of grouping, power and rates."""

import csv, math, numpy as np, json
from pathlib import Path
from scipy.spatial import cKDTree


def csvrows(p):
    return list(csv.DictReader(open(p + ".csv")))


def read(s):
    return csvrows("results/" + s)


def one(s, **where):
    rows = [r for r in read(s) if all(r[k] == str(v) for k, v in where.items())]
    assert len(rows) == 1
    return rows[0]


cat = read("catalog")
links = {
    r["source_id"]: (r["group"], r["split"])
    for r in cat + read("excluded")
    if r["group"]
}
sr = {r["source_id"]: r for r in csvrows("data/all")}
sr.update(
    {
        r["source_id"]: r
        for r in csvrows("data/sample_compact")
        if r["sample"] == "KF21"
        and float(r["parallax"]) >= 5 * float(r["parallax_error"])
    }
)
assert links.keys() == sr.keys()
# No near pair crosses groups including archived secondaries.
rows = list(sr.values())
az = np.radians([float(r["ra"]) for r in rows])
el = np.radians([float(r["dec"]) for r in rows])
xyz = np.column_stack([np.cos(az) * np.cos(el), np.sin(az) * np.cos(el), np.sin(el)])
ds = np.array([1000 / float(r["parallax"]) for r in rows])
for vectors, distance in [
    (xyz, 2 * math.sin(math.pi / 2160)),
    (xyz * ds[:, None], 0.2),
]:
    for i, j in cKDTree(vectors).query_pairs(distance):
        assert links[rows[i]["source_id"]] == links[rows[j]["source_id"]]
assert len(cat) == len(set(r["group"] for r in cat)) == 8574
for r in read("resources"):
    assert sum(int(r[k]) for k in ("setup_s", "on_s", "change_s", "idle_s")) == 86400
    assert int(r["idle_s"]) >= 0
    if r["mode"] != "flat":
        assert r["short_moves"] == "0"
for key, n in zip("ABC", [208, 207, 188]):
    assert (
        int(one("resources", split="test", mode="route", policy=key, trial=0)["visits"])
        == n
    )
for a, l, m, want in [
    (1, 10**11, "route", 0.211),
    (1, 10**11, "flat", 0.3367),
    (2, 10**9, "route", 35.821),
    (2, 10**9, "flat", 40.33),
]:
    r = one(
        "crossings", split="test", alpha=a, floor_W=l, mode=m, pair="B-C", stress="base"
    )
    assert abs(float(r["attain_p50"]) - want) < 0.005
# Compute independent scalar log-uniform rates without importing any pipeline component.
z = dict(np.load("scenario_cache.npz"))
lookup = {i: j for j, i in enumerate(z["ids"])}
selected = [
    lookup[int(r["source_id"])]
    for r in read("visits")
    if r["split"] == "test" and r["mode"] == "route" and r["policy"] == "B"
]
rates = []
for j in range(512):
    hi = z["hi"][j, 0]
    line = 10 * z["sefd"][j, 0] / math.sqrt(2 * 300 * 2.79) * 2.79 * 1e-26
    accum = 0
    for i in selected:
        power = 4 * math.pi * (z["d"][j, i] * 3.085677581491367e16) ** 2 * line
        keep = max(0, min(1, math.log10(hi / power) / math.log10(hi / 1e11)))
        accum += keep * (1 + 0.42 * z["P"][j, i])
    rates.append(
        accum * 0.1 * 0.01 * 0.001 * (580 - 141.2) / 800 * (18528 / 20000) / 24
    )
r = one(
    "rates",
    split="test",
    alpha=1,
    floor_W=10**11,
    mode="route",
    stress="base",
    r=0.42,
    metric="B",
)
assert np.allclose(
    np.quantile(rates, [0.16, 0.5, 0.84]),
    [float(r[k]) for k in ["p16", "p50", "p84"]],
    rtol=1e-11,
    atol=0,
)
assert json.load(open("results/diagnostics.json"))["geometry"]["n_agree"] == 1452
print("Group integrity, wall time, geometry, ranking and scalar rate checks passed")

# Distinguish an unattainable positive solution, endpoints and true reversals.
from contrasts import crossing, diff, winners

m, root = crossing(
    (
        np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        np.array([1.0, 1.0, 1.0, 0.0, 1.0, 1.0]),
    ),
    (
        np.array([2.0, 999.0, 1000.0, 0.0, 1.0, 1.0]),
        np.array([0.0, 0.0, 0.0, 1.0, 1.0, 0.0]),
    ),
)
assert m["n_forward_switch"] == 1 and m["n_reverse_switch"] == 1 and m["at_999"] == 1
assert m["n_attain"] == 2 and m["n_above"] == 1 and m["n_no_switch"] == 4
assert m["tied_throughout"] == 1 and m["null_ties"] == 2
assert root[0] == 2 and all(np.isnan(root[1:]))
a = np.array([1e-22, 1e-12, 1.0, 1e12])
assert (diff(a, np.nextafter(a, np.inf)) == 0).all() and (
    diff(a, np.zeros_like(a)) > 0
).all()
arr = np.stack([a, np.nextafter(a, np.inf), a * 0.5])
assert np.array_equal(winners(arr)[1][:, 0], [0.5, 0.5, 0])
for row in read("rates"):
    assert abs(sum(float(row[k]) for k in ("positive", "negative", "tie")) - 1) < 1e-12
assert (
    one(
        "rates",
        split="test",
        alpha=1,
        floor_W=10**11,
        stress="base",
        mode="route-strict",
        r="reply",
        metric="C",
    )["tie"]
    == "1.0"
)
for name in ["crossings", "retro_crossings"]:
    for row in read(name):
        assert (
            int(row["draws"])
            == int(row["n_no_switch"])
            + int(row["n_forward_switch"])
            + int(row["n_reverse_switch"])
            == 512
        )
        assert int(row["n_algebraic"]) == int(row["n_attain"]) + int(row["n_above"])
        assert not int(row["n_attain"]) or float(row["attain_p84"]) <= 999
assert sum(int(x["n_above"]) > 0 for x in read("crossings")) == 55
r = one(
    "crossings",
    split="test",
    alpha=2,
    floor_W=10**9,
    stress="noisy",
    mode="route",
    pair="B-C",
)
assert (r["n_algebraic"], r["n_attain"], r["n_no_switch"]) == ("495", "486", "26")
assert abs(float(r["attain_p50"]) - 49.93564) < 0.00001
for row in read("shift"):
    assert sum(int(row[k]) for k in ("n", "route_only", "other_only", "neither")) == 512
for row in read("retro_paired"):
    assert (
        sum(int(row[k]) for k in ("paired", "route_only", "flat_only", "neither"))
        == 512
    )
for row in read("retro_blocks"):
    assert sum(int(row[k]) for k in ("setup_s", "change_s", "on_s", "idle_s")) == 10800
    assert row["mode"] == "flat" or row["short_moves"] == "0"
assert len(read("retro_blocks")) == 13 * 2 * 2 * 3 * 8
for row in read("retro_crossings"):
    if row["trial"] != "0":
        continue
    original = one(
        "crossings",
        split=row["split"],
        alpha=row["alpha"],
        floor_W=row["floor_W"],
        mode=row["mode"],
        stress="base",
        pair="B-C",
    )
    for key in ["n_algebraic", "n_attain", "attain_p50", "null_p50", "reply_p50"]:
        assert row[key] == original[key]
s = one("retro_summary", split="test", alpha=2, Wolf="all")
assert (s["splits"], s["route_no_forward"], s["route_above999"], s["paired_draws"]) == (
    "12",
    "2348",
    "411",
    "3434",
)
assert (
    abs(
        float(one("retro_summary", split="test", alpha=1, Wolf="all")["shift_p50"])
        + 0.3439843
    )
    < 1e-6
)
assert (
    one("retro_crossings", trial=0, split="dev", alpha=2, mode="route")["n_attain"]
    == "0"
)
assert (
    one("retro_crossings", trial=13, split="test", alpha=2, mode="route")["n_attain"]
    == "335"
)
print(
    "Bounded crossings, ties, control denominators and grouped rerouting checks passed"
)
overlap = json.load(open("results/overlap.json"))
assert [overlap["67"][k] for k in "ABC"] == [200, 183, 185]
assert [overlap["466"][k] for k in "ABC"] == [201, 185, 185]
assert overlap["depth_gt1"] == 576
assert len(read("rates")) == 17444 and len(read("crossings")) == 825
assert len(read("retro_visits")) == 31912
print("Archived overlaps and output sizes verified")
