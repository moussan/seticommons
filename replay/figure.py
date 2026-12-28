"""One owner-facing chart using only the reported paired contrasts."""

import csv
from pathlib import Path
from xml.sax.saxutils import escape

r = {
    (x["screen"], x["arm"]): x
    for x in csv.DictReader(open("out/paired.csv"))
    if x["test"] == "detect" and x["T"] == "100"
}
s = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="552" viewBox="0 0 1000 552"><title>Splitting the budget at 100 years</title><desc>At equal cost the sign of the improvement depends on the screen. At four times sky cost all matched screens have negative point estimates.</desc><rect width="1000" height="552" fill="#ffffff"/><g font-family="DejaVu Sans, sans-serif">'
]


def txt(x, y, t, k=15, c="#19324b", heavy=400, anchor="start"):
    s.append(
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{k}" font-weight="{heavy}" fill="{c}">{escape(t)}</text>'
    )


def line(x, y, z, w, c, width=1):
    s.append(f'<path d="M{x} {y}L{z} {w}" stroke="{c}" stroke-width="{width}"/>')


def mark(x, y, j):
    if j == 0:
        s.append(f'<circle cx="{x}" cy="{y}" r="5.6" fill="#006d73"/>')
    else:
        s.append(f'<rect x="{x-5}" y="{y-5}" height="10" width="10" fill="#ae4e18"/>')


def X(p):
    return 650 + 145 * p


txt(35, 47, "Does a split budget improve detection at 100 years?", 27, heavy=700)
txt(
    35,
    81,
    "Simulated detection power for a half split minus radial alone, in percentage points",
    18,
)
for j, t in enumerate(["Equal cost per visit", "Sky visit costs four slots"]):
    mark(43 + 230 * j, 117, j)
    txt(58 + 230 * j, 122, t)
txt(959, 122, "95% paired bootstrap intervals", 14, "#536672", anchor="end")
for i in [-2, -1, 0, 1, 2]:
    x = X(i)
    line(x, 149, x, 445, "#7c909c" if i == 0 else "#e2e8ec", 2 if i == 0 else 1)
    txt(x, 469, str(i) if i <= 0 else "+" + str(i), 14, anchor="middle")
for i, (l, t) in enumerate(
    [
        ("old", "Original norm 4"),
        ("tight", "Tight Gaussian tail"),
        ("loose", "Looser Gaussian tail"),
        ("rank", "Full null with orbits"),
    ]
):
    y = 185 + i * 74
    txt(35, y + 5, t, 16, heavy=600)
    if i:
        line(35, y - 37, 960, y - 37, "#e2e8ec")
    for j, a in enumerate(["J", "J4"]):
        u = y - 13 + 26 * j
        v = r[l, a]
        x, lo, hi = [float(v[k]) * 100 for k in ("delta", "lo", "hi")]
        c = ["#006d73", "#ae4e18"][j]
        line(X(lo), u, X(hi), u, c, 2.4)
        for z in [lo, hi]:
            line(X(z), u - 4, X(z), u + 4, c, 1.8)
        mark(X(x), u, j)
        txt(301, u + 5, f"{x:+.2f}", 15, c, 600, "end")
txt(
    35,
    505,
    "Each survey targets 5% false positives. The original norm sets unequal per-star Gaussian tails.",
    15,
)
txt(
    35,
    531,
    "300 stars   •   10% host fraction   •   half photon thrust   •   50 slots per star per year",
    14,
    "#536672",
)
Path("comparison.svg").write_text("\n".join(s + ["</g></svg>"]) + "\n")
