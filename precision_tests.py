"""Regression and arithmetic checks on the two added tables."""

import numpy as np
from retrospective import read
from precision import bootstrap


def same(a, b):
    assert np.isclose(float(a), float(b), rtol=0, atol=2e-12, equal_nan=True), (a, b)


def key(row):
    return row["trial"], row["split"], row["alpha"]


old = {key(r): r for r in read("retro_paired") if r["r"] == "0"}
main = {
    (r["split"], r["alpha"]): r
    for r in read("shift")
    if r["stress"] == "base"
    and r["against"] == "flat"
    and (r["alpha"], r["floor_W"]) in [("1", "100000000000"), ("2", "1000000000")]
}
rows = read("retro_precision")
assert len(rows) == 112
for r in rows:
    assert (
        sum(int(r[k]) for k in ("paired", "route_only", "flat_only", "neither")) == 512
    )
    assert int(r["replicates"]) == 500
    assert int(r["valid_bootstraps"]) == (500 if int(r["paired"]) else 0)
    if not int(r["paired"]):
        assert all(np.isnan(float(r[k])) for k in ("shift_p50", "mc025", "mc975"))
    if r["condition"] == "as_scheduled":
        prior = old[key(r)]
        for k in ("paired", "route_only", "flat_only", "neither"):
            assert r[k] == prior[k]
        for q in ("p16", "p50", "p84"):
            same(r["shift_" + q], prior["relative_" + q])
        if r["trial"] == "0":
            for k in ("mc025", "mc975"):
                same(r[k], main[r["split"], r["alpha"]][k])
    if (
        r["condition"] == "remove_yield"
        and r["alpha"] == "2"
        and r["split"] == "test"
        and r["trial"] == "4"
    ):
        same(r["shift_p50"], -0.029982292131579436)

for r in read("precision_summary"):
    include = [
        v
        for v in rows
        if 1 <= int(v["trial"]) <= 12
        and all(v[k] == r[k] for k in ("split", "alpha", "condition"))
    ]
    assert len(include) == 12
    shifts = [float(v["shift_p50"]) for v in include if int(v["paired"])]
    assert len(shifts) == int(r["contributors"])
    assert int(r["paired"]) == sum(int(v["paired"]) for v in include)
    same(np.median(shifts), r["shift_p50"])
    if r["condition"] == "as_scheduled":
        table = next(
            v
            for v in read("retro_summary")
            if v["Wolf"] == "all"
            and v["split"] == r["split"]
            and v["alpha"] == r["alpha"]
        )
        same(table["shift_p50"], r["shift_p50"])
    if r["split"] == "test":
        expected = {
            ("1", "as_scheduled"): (-0.36000033540238185, -0.33216521993310355),
            ("2", "as_scheduled"): (-0.15448122858960828, -0.14845210208340434),
            ("1", "remove_yield"): (-0.3677944420022353, -0.3388148571192504),
            ("2", "remove_yield"): (-0.08713512826283602, -0.08701269324219901),
        }
        limits = expected[r["alpha"], r["condition"]]
        same(r["mc025"], limits[0])
        same(r["mc975"], limits[1])
        if r["condition"] == "remove_yield":
            assert r["paired"] == "6144"

# Missing draws, duplicates, empty resample and finite pair are distinct.
idx = np.array([[0, 1, 1], [0, 0, 0], [1, 1, 2], [0, 1, 2]])
assert np.allclose(
    bootstrap(np.array([np.nan, 1.0, 3.0]), idx),
    [1.0, np.nan, 1.0, 2.0],
    equal_nan=True,
)
print(
    "Retrospective counts, conditional medians, fixed-route removal and bootstrap precision passed"
)
