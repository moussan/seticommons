"""Test whether a constant background plus paired release fits all the boxes."""

import numpy as np

# Ppm. Numerical reading allowances for both center and bar length, in
# the order O2, CO, Ar, N2. Sensitivity assumptions, not new measurements.
READ = np.array([10.0, 5.0, 25.0, 100.0])


def box(v, e, t):
    width = READ + t * (e + READ)
    low, high = v - width, v + width
    if np.any(low[:, 2] <= 0):
        raise ValueError("Ar denominator")
    return np.maximum(low, 0), high


def invariant(v, e, t, model, r=1.0):
    lo, hi = box(v, e, t)
    w = {
        "paired": [-2 * r, 1.0, 0.0, 0.0],
        "oxygen": [1.0, 0.0, 0.0, 0.0],
        "carbon": [0.0, 1.0, 0.0, 0.0],
        "nitrogen": [0.0, 0.0, 0.0, 1.0],
    }[model]
    pos = np.maximum(w, 0)
    neg = np.minimum(w, 0)
    yl, yh = lo @ pos + hi @ neg, hi @ pos + lo @ neg
    # A single shared Ar per observation. Use the right sign at both ends.
    left = yl / np.where(yl < 0, lo[:, 2], hi[:, 2])
    right = yh / np.where(yh < 0, hi[:, 2], lo[:, 2])
    return left.max(), right.min(), int(left.argmax()), int(right.argmin())


def need(v, e, model, r=1.0):
    a, b = 0.0, 8.0
    for _ in range(55):
        t = (a + b) / 2
        l, h, *_ = invariant(v, e, t, model, r)
        if l > h:
            a = t
        else:
            b = t
    l, h, i, j = invariant(v, e, b, model, r)
    if l > h:
        raise ValueError("No fit at eight widths")
    return b, (l + h) / 2, i, j


def witness(v, e, t, model):
    """Construct an example with nonzero native oxygen and CO."""
    left, right, *_ = invariant(v, e, t, model)
    if left > right or model not in ("paired", "oxygen"):
        raise ValueError("No constructed example")
    d = (left + right) / 2
    lo, hi = box(v, e, t)
    out = []
    for low, high in zip(lo, hi):
        ol, cl, al = low[:3]
        oh, ch, ah = high[:3]
        if model == "paired":
            if d >= 0:
                raise ValueError("This example uses negative d")
            # cl-2 oh <= d Ar <= ch-2 ol
            a = (max(al, (ch - 2 * ol) / d) + min(ah, (cl - 2 * oh) / d)) / 2
            o = (max(ol, (cl - d * a) / 2) + min(oh, (ch - d * a) / 2)) / 2
            c = d * a + 2 * o
        else:
            a = (max(al, ol / d) + min(ah, oh / d)) / 2
            o, c = d * a, (cl + ch) / 2
        out.append([o, c, a])
    w = np.array(out)
    if not (np.all(w >= lo[:, :3] - 1e-6) and np.all(w <= hi[:, :3] + 1e-6)):
        raise ValueError("Witness violates bounds")
    o, c, a = w.T
    if model == "paired":
        # Allocate half of the smallest CO/Ar to a common native background.
        b_c = 0.5 * min(c / a)
        b_o = (b_c - d) / 2
        q = o - b_o * a
        if not (np.all(q >= 0) and np.allclose(c, b_c * a + 2 * q)):
            raise ValueError("Source failed conservation")
    else:
        q, b_c, b_o = o * 0, c / a, d
        if not np.allclose(o, b_o * a):
            raise ValueError("Dilution failure")
    return w, q, np.broadcast_to(b_c, a.shape), b_o
