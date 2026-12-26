"""Recover only the matched MY31–32 points from a fixed public PDF.
No raw source material is written to disk unless the reader saves their own copy.
"""

import hashlib
import urllib.request
from pathlib import Path

import numpy as np
import pymupdf as fitz

PDF = "https://api-digital.inta.es/api/core/bitstreams/d04d68b4-1001-4370-989f-4aac740c2c2d/content"
DIGEST = "7fc1faab0341df1c7847824bdff6efc8c8d1d4be05f0b6d8a5ab8dc33cf22f29"
# First ingests and experiment identifiers from Trainer et al., Table 1.
TID = np.array(
    [25012, 25027, 25084, 25088, 25095, 25106, 25150, 25172, 25195, 25217, 25232]
)
SOL = np.array(
    [
        45.95,
        77.88,
        278.54,
        284.96,
        292.10,
        321.67,
        434.88,
        538.94,
        638.05,
        753.93,
        830.88,
    ]
)
LS = np.array(
    [
        175.59,
        194.34,
        320.77,
        324.48,
        328.56,
        344.92,
        40.89,
        87.87,
        134.67,
        198.85,
        247.83,
    ]
)
# Plot axes in PDF points, vertical labels converted to ppm by number.
# (page index, early year RGBs, number of marker path segments, x0, x360,
#  upper ordinate, upper ppm, lower ordinate, lower ppm).
CONFIG = {
    "O2": (
        9,
        [(50, 255, 50), (0, 205, 0)],
        4,
        270.196,
        492.936,
        349.827,
        2000,
        413.501,
        1000,
    ),
    "CO": (
        10,
        [(255, 84, 84), (171, 0, 0)],
        18,
        261.090,
        492.959,
        107.958,
        1000,
        215.185,
        200,
    ),
    "Ar": (
        9,
        [(255, 143, 255), (255, 28, 255)],
        4,
        270.196,
        492.936,
        207.584,
        30000,
        292.448,
        20000,
    ),
    "N2": (
        9,
        [(152, 152, 255), (50, 50, 255)],
        3,
        270.196,
        492.936,
        207.584,
        30000,
        292.448,
        20000,
    ),
}


def pdf_bytes(path=None):
    if path is None:
        with urllib.request.urlopen(PDF, timeout=60) as resp:
            raw = resp.read(5000000)
    else:
        raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Unexpected edition. Recheck figure axes and experiment IDs.")
    return raw


def require(rule, message):
    if not rule:
        raise ValueError(message)


def get_data(path=None):
    doc = fitz.open(stream=pdf_bytes(path), filetype="pdf")
    pages = {p: doc[p].get_drawings() for p in [9, 10]}
    centers, errors, offsets = [], [], []
    for name, (p, palette, n, x0, x360, y1, v1, y2, v2) in CONFIG.items():
        scale = (v1 - v2) / (y2 - y1)
        for color, times in zip(palette, [LS[:6], LS[6:]]):
            bars, marks = [], []
            for obj in pages[p]:
                if tuple(round(c * 255) for c in obj.get("fill") or []) != color:
                    continue
                r = obj["rect"]
                if p == 9 and r.y0 < 190 or p == 10 and r.y1 > 232:
                    continue
                x = (r.x0 + r.x1) / 2
                if len(obj["items"]) == 1 and r.width < 0.6 and r.height > 0.65:
                    bars.append((x, r.y0, r.y1))
                if len(obj["items"]) == n and 2.5 < r.width < 7.5:
                    marks.append((x, (r.y0 + r.y1) / 2))
            require(len(marks) == len(bars) == len(times), "Symbol count " + name)
            for ls, (x, y), (bx, top, bot) in zip(times, sorted(marks), sorted(bars)):
                dx = 360 * (x - x0) / (x360 - x0) - ls
                require(
                    abs(dx) < 0.16 and abs(bx - x) < 0.05 and top < y < bot,
                    "Match " + name,
                )
                centers.append(v1 + (y1 - y) * scale)
                # The plotted error bars can be asymmetric about a diamond.
                errors.append(max(y - top, bot - y) * scale)
                offsets.append(dx)
    val = np.array(centers).reshape(4, -1).T
    err = np.array(errors).reshape(4, -1).T
    # Fig 13a O2/Ar black squares. The sol window excludes MY33 and later.
    alt = []
    for obj in doc[20].get_drawings():
        if not obj["fill"] or max(obj["fill"]) > 0.1:
            continue
        for kind, r, *_ in obj["items"]:
            if kind != "re" or not 216 < r.x0 < 359 or not 106 < r.y0 < 210:
                continue
            if abs(r.width - 2.56) < 0.04 and abs(r.height - 2.56) < 0.04:
                x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
                alt.append(
                    (
                        (x - 213.263) * 500 / (299.391 - 213.263),
                        0.11 - (y - 106.284) * 0.04 / (189.753 - 106.284),
                    )
                )
    require(len(alt) == 11, "Cross-plot count")
    sol, ratio = np.array(sorted(alt)).T
    require(max(abs(sol - SOL)) < 1.1, "Cross-plot time mismatch")
    delta = val[:, 0] / val[:, 2] - ratio
    require(max(abs(delta)) < 0.0005, "Cross-plot ratio mismatch")
    return val, err, np.array(offsets).reshape(4, -1).T, delta
