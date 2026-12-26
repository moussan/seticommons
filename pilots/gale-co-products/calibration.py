"""Calibration sensitivity. No assumed correlation is estimated from these data."""

import numpy as np

from seasonal import READ

TYPICAL = np.array([0.18, 0.061, 0.020, 0.032])


def scales(v, e, scenario):
    if scenario == "bars":
        return e + READ
    if scenario != "table_floor":
        raise ValueError(scenario)
    # Table 3 supplies typical uncertainties. Enforcing these as minimum
    # *assumed scales* is a stress scenario, not a calibration result.
    return np.maximum(e + READ, TYPICAL * v)


def envelope(v, s, z, rho):
    if not 0 <= rho <= 1:
        raise ValueError(rho)
    o, c = v.mean(axis=0)[:2]
    so, sc = (
        np.sqrt((1 - rho) * np.sum(s * s, axis=0) + rho * np.sum(s, axis=0) ** 2)
        / len(v)
    )[:2]
    den = o - READ[0] - z * so
    u = (c + READ[1] + z * sc) / (2 * den) if den > 0 else float("inf")
    return u, so, sc


def rho_cut(v, s, z):
    if envelope(v, s, z, 0)[0] >= 0.5:
        return 0.0
    if envelope(v, s, z, 1)[0] < 0.5:
        return 1.0
    a, b = 0.0, 1.0
    for _ in range(50):
        m = (a + b) / 2
        if envelope(v, s, z, m)[0] < 0.5:
            a = m
        else:
            b = m
    return b
