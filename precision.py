"""Numerical precision and Wolf 359 influence on the already selected visits."""

from collections import defaultdict

import numpy as np

from common import limit, survival, write
from contrasts import crossing, quant
from partitions import WOLF
from retrospective import extend, read


def bootstrap(shifts, indices):
    """Sample all scenario indices together, then condition within each replicate."""
    draws = shifts[indices]
    ok = np.isfinite(draws).any(axis=1)
    medians = np.full(len(indices), np.nan)
    if ok.any():
        medians[ok] = np.nanmedian(draws[ok], axis=1)
    return medians


def bounds(medians):
    finite = medians[np.isfinite(medians)]
    lo, hi = np.quantile(finite, [0.025, 0.975]) if finite.size else (np.nan, np.nan)
    return dict(
        replicates=len(medians), valid_bootstraps=len(finite), mc025=lo, mc975=hi
    )


def main():
    z = dict(np.load("scenario_cache.npz"))
    rs = read("retro_visits")
    extend(z, rs)
    lookup = {i: j for j, i in enumerate(z["ids"])}
    visits = defaultdict(list)
    for row in rs + read("visits"):
        if row["policy"] in ("B", "C") and row["mode"] in ("route", "flat"):
            key = (int(row["trial"]), row["split"], row["mode"], row["policy"])
            visits[key].append(lookup[int(row["source_id"])])
    n = len(z["hi"])
    assert n == 512
    idx = np.random.default_rng(28002).integers(n, size=(500, n))
    details = []
    aggregate = []
    wolf = lookup[WOLF]
    for alpha, floor in [(1, 1e11), (2, 1e9)]:
        w = (
            survival(limit(z["sefd"]) * z["d"] ** 2, alpha, floor, z["hi"])
            * (0.58 - 0.1412)
            / 0.8
            * 0.9264
            * 0.1
            * 0.001
            / 24
        )
        x, y = w * 0.01, w * z["P"] * 0.01
        for split in ("test", "dev"):
            for omit in (False, True):
                label = "remove_yield" if omit else "as_scheduled"
                common = dict(
                    split=split, alpha=alpha, floor_W=int(floor), condition=label
                )
                samples = []
                meds = []
                pooled = []
                counts = []
                for trial in range(14):
                    roots = {}
                    meta = {}
                    for mode in ("route", "flat"):
                        rates = {}
                        for policy in ("B", "C"):
                            selected = visits[trial, split, mode, policy]
                            assert len(selected) > 0
                            meta[mode + "_" + policy + "_wolf"] = int(wolf in selected)
                            # No reset, reschedule, replacement or refund of wall time.
                            keep = [i for i in selected if not omit or i != wolf]
                            rates[policy] = (x[:, keep].sum(1), y[:, keep].sum(1))
                        result, roots[mode] = crossing(rates["B"], rates["C"])
                        for key in (
                            "n_algebraic",
                            "n_above",
                            "n_forward_switch",
                            "at_999",
                            "n_no_switch",
                        ):
                            meta[mode + "_" + key] = result[key]
                        good = roots[mode][np.isfinite(roots[mode])]
                        meta.update(quant(good, mode + "_strict_"))
                    route, flat = roots["route"], roots["flat"]
                    a, b = np.isfinite(route), np.isfinite(flat)
                    shifts = route / flat - 1
                    joint = shifts[a & b]
                    reps = bootstrap(shifts, idx)
                    row = dict(
                        **common,
                        trial=trial,
                        draws=n,
                        paired=len(joint),
                        route_only=int((a & ~b).sum()),
                        flat_only=int((b & ~a).sum()),
                        neither=int((~a & ~b).sum()),
                        **meta,
                        **quant(joint, "shift_"),
                        **bounds(reps),
                    )
                    details.append(row)
                    if 1 <= trial <= 12:
                        counts.append(row)
                        pooled.extend(joint)
                        if len(joint):
                            samples.append(reps)
                            meds.append(np.median(joint))
                # Shared index resampling respects common scenarios across partitions.
                # Retain exactly the partitions contributing to the observed statistic.
                mat = np.array(samples)
                joint_ok = np.isfinite(mat).all(axis=0)
                all_medians = np.full(len(idx), np.nan)
                all_medians[joint_ok] = np.median(mat[:, joint_ok], axis=0)
                totals = {
                    key: sum(c[key] for c in counts)
                    for key in ("draws", "paired", "route_only", "flat_only", "neither")
                }
                aggregate.append(
                    dict(
                        **common,
                        partitions=len(counts),
                        contributors=len(meds),
                        **totals,
                        **quant(meds, "shift_"),
                        **bounds(all_medians),
                        pooled_diagnostic=np.median(pooled),
                    )
                )
    write("retro_precision", details)
    write("precision_summary", aggregate)


if __name__ == "__main__":
    main()
