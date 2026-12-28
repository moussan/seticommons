"""Secondary check of every published count decision from integer count arrays.
Run after bash run.sh. Does not import the estimators."""

from pathlib import Path
import math, csv
import numpy as np
from functools import lru_cache


def read(name):
    with open("out/" + name + ".csv") as f:
        return list(csv.DictReader(f))


@lru_cache(maxsize=3)
def blocks(case, T):
    with np.load(f"scratch/{case}{T}.npz", allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def rows(case, T, key):
    a = blocks(case, T)[key]
    assert a.min() >= 0 and a.max() <= 300
    return np.split(a, 2, axis=1)


def check():
    C = read("counts")
    D = read("decisions")
    gr = {}
    for d in C:
        case, T, arm, tag = (d[k] for k in ("case", "T", "arm", "screen"))
        train, test = rows(case, T, arm + "_" + tag)
        n = int(d["n"])
        assert n == test.shape[1]
        assert int(d["nR"]) + (4 if arm.endswith("4") else 1) * int(
            d["nS"]
        ) <= 50 * int(T)
        if case == "base":
            gr.setdefault(T, []).append((arm, tag))
            expected = 285 * (
                0.608
                + 0.392
                * 0.8
                * sum(10 * 300 ** ((j + 0.5) / 32) <= 2 * int(T) for j in range(32))
                / 32
            )
            assert abs(float(d["retained0"]) - expected) < 0.3
        assert (
            abs(float(d["excess"]) - 10 * (test[1].sum() - test[0].sum()) / n) < 1e-10
        )
    assert len(gr) == 30
    for T, a in gr.items():
        assert all(
            (arm, tag) in a
            for arm in ("R", "J", "S", "J4", "S4")
            for tag in ("tight", "loose", "old", "rank")
        )
        rr = read("rank" + T)
        assert len(rr) == 1500
        for r in rr:
            m = int(r["m"])
            p = int(r["rank"]) / (1 + m)
            assert 0 <= 0.015 - p < 1 / (1 + m)
    err = []
    for d in D:
        case, T, arm, tag = (d[k] for k in ("case", "T", "arm", "screen"))
        key = arm + "_" + tag
        train, v = rows(case, T, key)
        if case == "mismatch":
            train = rows("base", T, key)[0]
        k = int(d["k"])
        q = float(d["gamma"])
        assert 0 <= q <= 1
        high = d["test"] == "detect"
        i = int(d["test"] == "exclude")
        goal = 0.90 if d["test"] == "p90" else 0.05
        if d["guard"] == "1":
            goal -= math.sqrt(math.log(20) / (2 * train.shape[1]))

        def f(a):
            n = int((a > k).sum() if high else (a < k).sum())
            m = int((a == k).sum())
            return n / len(a), (n + q * m) / len(a), (n + m) / len(a)

        err.append(abs(f(train[i])[1] - goal))
        for a, label in [(v[i], "size"), (v[1 - i], "power")]:
            for val, prefix in zip(f(a), ["whole_", "", "incl_"]):
                err.append(abs(val - float(d[prefix + label])))
    assert max(err) < 1.0e-12
    decisions = {
        (d["T"], d["arm"], d["screen"], d["test"]): float(d["power"])
        for d in D
        if d["case"] == "base" and d["guard"] == "0"
    }
    P = read("paired")
    for r in P:
        p = decisions[r["T"], r["arm"], r["screen"], r["test"]]
        q = decisions[r["T"], "R", r["screen"], r["test"]]
        assert abs(p - q - float(r["delta"])) < 1e-12
    print(len(C), "count rows,", len(D), "policy rows,", len(P), "paired contrasts")
    print("largest probability discrepancy", max(err))
    print("all 30 grids and 45000 reference ranks verified")


if __name__ == "__main__":
    check()
