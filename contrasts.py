"""Numerical tie handling and finite-domain linear comparisons."""

import numpy as np

EPS = 128 * np.finfo(np.float64).eps
BOUND = 999.0


def clean(x, *rates):
    return np.where(abs(x) <= EPS * np.maximum.reduce([abs(v) for v in rates]), 0.0, x)


def diff(x, y):
    return clean(x - y, x, y)


def quant(x, prefix=""):
    q = np.quantile(x, [0.16, 0.5, 0.84]) if len(x) else [np.nan] * 3
    return {prefix + k: float(v) for k, v in zip(("p16", "p50", "p84"), q)}


def winners(arr):
    top = arr.max(axis=0)
    tied = diff(arr, np.broadcast_to(top, arr.shape)) == 0
    return tied, tied / tied.sum(axis=0)


def crossing(base, other):
    a = diff(base[0], other[0])
    b = diff(base[1], other[1])
    end = diff(base[0] + BOUND * base[1], other[0] + BOUND * other[1])
    fw = (a < 0) & (b > 0)
    rv = (a > 0) & (b < 0)
    algebraic = np.full(len(a), np.nan)
    np.divide(-a, b, out=algebraic, where=fw | rv)
    # A boundary tie is attainable equality, but not a strict sign reversal.
    reached = (fw | rv) & (end == 0)
    inside = ((a < 0) & (end > 0)) | ((a > 0) & (end < 0))
    assert np.all(~inside | (fw | rv))
    yes = inside | reached
    root = np.where(reached, BOUND, algebraic)
    n = len(a)
    out = dict(
        draws=n,
        frac_null_win=np.mean(a > 0),
        frac_reply_win=np.mean(b > 0),
        null_ties=int((a == 0).sum()),
        reply_ties=int((b == 0).sum()),
        frac_positive=fw.mean(),
        frac_reverse=rv.mean(),
        n_algebraic=int(fw.sum()),
        n_attain=int((fw & yes).sum()),
        frac_attain=(fw & yes).mean(),
        n_above=int((fw & ~yes).sum()),
        reverse_algebraic=int(rv.sum()),
        reverse_attain=int((rv & yes).sum()),
        n_forward_switch=int((fw & inside).sum()),
        n_reverse_switch=int((rv & inside).sum()),
        at_999=int(reached.sum()),
        n_no_switch=int((~inside).sum()),
        no_switch_fraction=(~inside).mean(),
        never_ahead=int(((a <= 0) & (end <= 0)).sum()),
        never_behind=int(((a >= 0) & (end >= 0)).sum()),
        tied_throughout=int(((a == 0) & (end == 0)).sum()),
        **quant(algebraic[fw], "algebraic_"),
        **quant(root[fw & yes], "attain_"),
        **quant(algebraic[rv], "reverse_alg_"),
        **quant(root[rv & yes], "reverse_attain_"),
        **quant(a, "null_"),
        **quant(b, "reply_"),
        **quant(end, "at_limit_"),
    )
    # Unconditional empirical quantiles, ordered beyond-domain/missing forward
    # crossings after finite ones. Do not silently drop noncrossing draws.
    ordered = np.sort(np.where(fw & inside, root, np.inf))
    for p in (16, 50, 84):
        t = ordered[int(np.ceil(n * p / 100)) - 1]
        out[f"all_forward_p{p}"] = float(t) if np.isfinite(t) else "no_forward_switch"
    return out, np.where(fw & inside, root, np.nan)
