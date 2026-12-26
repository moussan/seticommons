"""Public-data Mars paired-gas study. Run from the study directory."""

import csv
import math
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np

from calibration import envelope, rho_cut, scales
from extract import SOL, TID, get_data
from seasonal import READ, need, witness

Z = math.sqrt(19)
GN = NormalDist().inv_cdf(0.95)
N = 200000
SEED = 262612


def write(name, fields, rows):
    def cell(x):
        return f"{x:.8g}" if isinstance(x, (float, np.floating)) else str(x)

    with Path(name + ".csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows([cell(x) for x in row] for row in rows)


def limit(v, e, z=Z, w=None, mult=1.0, floor=0.0):
    """Upper bound on rF/K for a fixed, nonnegative set of TID weights."""
    w = np.ones(len(v)) / len(v) if w is None else np.array(w) / sum(w)
    o, c = (w @ v)[:2]
    s = e + READ
    s[:, 0] = np.maximum(s[:, 0], floor * v[:, 0])
    so, sc = (w @ s)[:2] * mult
    den = o - READ[0] - z * so
    return (c + READ[1] + z * sc) / (2 * den) if den > 0 else float("inf")


def simulations(v, s, z):
    """Size and power of the primary decision rule at fixed measurement scales."""
    so, sc = s.mean(0)[:2]
    o = v[:, 0].mean()
    rng = np.random.default_rng(SEED)
    for model in [
        "independent",
        "common_anticorrelated",
        "two_state",
        "unmodeled_bias",
        "double_scatter",
        "skewed_tail",
    ]:
        if model == "independent":
            err = rng.normal(size=(N, 2)) @ (np.linalg.norm(s[:, :2], axis=0) / len(v))
        elif model in ["two_state", "skewed_tail"]:
            # Centered, variance one, least-favorable sign at the decision boundary.
            p = 0.049 if model == "two_state" else 0.20
            err = np.where(
                rng.random(N) < p, math.sqrt((1 - p) / p), -math.sqrt(p / (1 - p))
            ) * (so + sc)
        else:
            err = (
                rng.normal(size=N) * (so + sc) * (2 if model == "double_scatter" else 1)
            )
        if model == "unmodeled_bias":
            err += 0.30 * o  # O biased high and CO low, each by 15% of mean O
        for f in [0.5, 0.35, 0.20]:
            # Natural CO = 0. Worst allowed digitization direction for size.
            contrast = o * (1 - 2 * f) + err + sum(READ[:2])
            rejected = int((contrast > sum(READ[:2]) + z * (so + sc)).sum())
            yield (
                model,
                f,
                "false_exclusion" if f == 0.5 else "power",
                N,
                rejected,
                rejected / N,
            )


def run(path):
    v, e, x, d = get_data(path)
    write(
        "audit",
        "TID sol_first primary max_abs_Ls_delta_deg O2_Ar_crossplot_delta CO_over_twice_O2",
        [
            (tid, sol, int(i < 10), max(abs(x[i])), d[i], v[i, 1] / (2 * v[i, 0]))
            for i, (tid, sol) in enumerate(zip(TID, SOL))
        ],
    )
    main, err = v[:10], e[:10]
    # Sensitivity rows below are not separate decisions.
    pooled = [
        ("primary", main, err, None),
        ("include_830", v, e, None),
        ("only_MY31", v[:6], e[:6], None),
        ("only_MY32", v[6:10], e[6:10], None),
        ("years_equal", main, err, [1 / 6] * 6 + [1 / 4] * 4),
        ("night_only", main, err, [1, 1, 0, 1, 1, 0, 1, 1, 1, 1]),
    ]
    pooled += [
        ("omit_" + str(tid), np.delete(main, i, 0), np.delete(err, i, 0), None)
        for i, tid in enumerate(TID[:10])
    ]
    rows = []
    for name, b, s, w in pooled:
        o, c = np.average(b, axis=0, weights=w)[:2]
        u = limit(b, s, Z, w)
        rows.append(
            (
                name,
                o,
                c,
                c / (2 * o),
                limit(b, s, GN, w),
                u,
                2 * u,
                limit(b, s, Z, w, 2),
                limit(b, s, Z, w, floor=0.18),
            )
        )
    write(
        "limits",
        "sample mean_O2_ppm mean_CO_ppm central gaussian95 cantelli95 r_at_half double_SD_95 O2_18pct_floor_95",
        rows,
    )
    print("Primary", rows[0])
    u = limit(main, err)
    write(
        "retention",
        "K gain_error r upper_source_fraction half_excluded",
        [
            (
                k,
                b,
                r,
                min(1.0, k * u * (1 + b) / (1 - b) / r),
                int(k * u * (1 + b) / (1 - b) / r < 0.5),
            )
            for k in [1.0, 1.1, 1.25, 1.3, 1.5]
            for b in [0.0, 0.05, 0.10, 0.15]
            for r in [1.0, 0.9, 0.8, 0.75, 0.5, 0.25]
        ],
    )
    # A single primary comparison. All template fits below are diagnostics.
    fits = []
    for tag, b, s in [
        ("primary", main, err),
        ("include_830", v, e),
        ("table_floor", main, scales(main, err, "table_floor") - READ),
    ]:
        for model, r in [("nitrogen", 1.0), ("oxygen", 1.0), ("carbon", 1.0)] + [
            ("paired", a) for a in [0.1, 0.25, 0.5, 0.75, 1.0]
        ]:
            t, intercept, i, j = need(b, s, model, r)
            fits.append(
                (
                    tag,
                    model,
                    r if model == "paired" else "",
                    t,
                    intercept,
                    TID[i],
                    TID[j],
                )
            )
    write(
        "seasonal", "sample invariant r min_width intercept lower_TID upper_TID", fits
    )
    examples = []
    for model in ("paired", "oxygen"):
        w, q, bc, bo = witness(main, err, 2.0, model)
        for i, (o, c, a) in enumerate(w):
            examples.append(
                (model, TID[i], o / a, c / a, bo, bc[i], q[i] / a, q[i] / o)
            )
        print(
            "Example",
            model,
            "pooled",
            q.sum() / w[:, 0].sum(),
            "range",
            min(q / w[:, 0]),
            max(q / w[:, 0]),
        )
    write(
        "examples",
        "model TID fitted_O2_Ar fitted_CO_Ar native_O2_Ar native_CO_Ar source_O2_Ar source_fraction",
        examples,
    )
    trials = []
    corr = []
    for scenario in ["bars", "table_floor"]:
        s = scales(main, err, scenario)
        print(scenario, "rho boundary", rho_cut(main, s, Z))
        for rho in [0, 0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.75, 1]:
            cap, so, sc = envelope(main, s, Z, rho)
            g = envelope(main, s, GN, rho)[0]
            corr.append((scenario, rho, so, sc, cap, g, int(cap < 0.5)))
        for tag, z in [("cantelli", Z), ("gaussian", GN)]:
            trials.extend((scenario, tag, *row) for row in simulations(main, s, z))
    write(
        "correlation",
        "scale rho O2_mean_SD_ceiling CO_mean_SD_ceiling cantelli95 gaussian95 half_excluded_cantelli",
        corr,
    )
    write(
        "trials",
        "scale rule noise true_fraction metric trials exclusions frequency",
        trials,
    )
    print("Other seasonal scale")
    stress = scales(main, err, "table_floor") - READ
    for model in ["paired", "nitrogen", "oxygen", "carbon"]:
        print(model, need(main, stress, model)[0])
    print("Maximum Fig 13 check discrepancy", max(abs(d)))
    print("Critical symmetric gain", (0.5 - u) / (0.5 + u))
    print(
        "Half-source margin / SD ceiling",
        ((main[:, 0] - main[:, 1]).mean() - sum(READ[:2]))
        / sum((err + READ).mean(0)[:2]),
    )


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else None)
