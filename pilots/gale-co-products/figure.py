"""Generate the original sensitivity chart using only derived limits."""

import sys
from math import sqrt
from pathlib import Path

import numpy as np

from calibration import envelope, rho_cut, scales
from extract import get_data


def draw(path=None):
    v, e, *_ = get_data(path)
    v, e = v[:10], e[:10]
    z = sqrt(19)
    ink, slate, red, blue, paper = "#12263b", "#455b6b", "#a7391b", "#086864", "#fcfaf5"
    nodes = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1050 628" width="1050" height="628" role="img" aria-labelledby="title desc">',
        '<title id="title">How shared errors change the oxygen limit</title>',
        '<desc id="desc">For an equal-retention splitter at Gale, the upper limit crosses half at a correlation cap of 0.358 under typical-error floors. Using the plotted bars alone, the upper limit remains below half.</desc>',
        f'<rect width="1050" height="628" fill="{paper}"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def txt(x, y, label, size=17, color=ink, bold=0, align="start"):
        nodes.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{align}" font-weight="{700 if bold else 400}">{label}</text>'
        )

    def line(x, y, p, q, c, width=1, dash="none"):
        nodes.append(
            f'<line x1="{x}" y1="{y}" x2="{p}" y2="{q}" stroke="{c}" stroke-width="{width}" stroke-dasharray="{dash}"/>'
        )

    def X(t):
        return round(114 + 665 * t, 2)

    def Y(t):
        return round(480 - 301 * min(t, 1.0), 2)

    txt(40, 42, "GALE CRATER    /    10 EARLY SAM EXPERIMENTS", 16, red, 1)
    txt(40, 91, "How shared errors change the oxygen limit", 34, ink, 1)
    txt(
        40,
        125,
        "Equal CO retention and matched weights. Lower curves put tighter limits on a source.",
        19,
        slate,
    )
    txt(113, 161, "Upper limit on the share of sampled oxygen", 16, slate, 1)
    for i in (0, 0.25, 0.5, 0.75, 1):
        line(X(0), Y(i), X(1), Y(i), "#cfd5d5")
        txt(98, Y(i) + 6, f"{i:.0%}", 16, slate, 0, "end")
    for rho in (0, 0.2, 0.4, 0.6, 0.8, 1):
        line(X(rho), Y(0), X(rho), Y(0) + 6, slate)
        txt(X(rho), 508, f"{rho:.1f}", 16, slate, 0, "middle")
    line(X(0), Y(0.5), X(1), Y(0.5), ink, 2, "7 6")
    txt(800, Y(0.5) + 6, "Half of the oxygen", 17, ink, 1)
    for scenario, c in [("table_floor", red), ("bars", blue)]:
        s = scales(v, e, scenario)
        vals = [envelope(v, s, z, t)[0] for t in np.linspace(0.0, 1.0, 201)]
        pts = " ".join(f"{X(i / 200)},{Y(val)}" for i, val in enumerate(vals))
        nodes.append(
            f'<polyline fill="none" stroke="{c}" stroke-width="5" points="{pts}"/>'
        )
    txt(800, 185, "Typical errors", 18, red, 1)
    txt(800, 208, "as minimums", 17, red)
    txt(800, 233, "No useful limit", 16, slate)
    txt(800, 254, "at high correlation", 16, slate)
    txt(800, 371, "Plotted errors", 18, blue, 1)
    txt(800, 395, "39.0% at 1.0", 17, blue)
    t = rho_cut(v, scales(v, e, "table_floor"), z)
    line(X(t), Y(0.5), X(t), Y(0.5) - 60, red, 1.7)
    nodes.append(
        f'<circle cx="{X(t)}" cy="{Y(0.5)}" r="7" fill="{red}" stroke="{paper}" stroke-width="2"/>'
    )
    txt(X(t) - 10, Y(0.5) - 65, f"Crosses at {t:.3f}", 17, red, 1, "middle")
    txt(
        445,
        545,
        "Maximum allowed correlation between sessions within each gas",
        17,
        ink,
        1,
        "middle",
    )
    line(40, 566, 1010, 566, "#cfd5d5")
    txt(
        40,
        591,
        "Conditional 95% Cantelli limits, capped at 100%. Both scenarios include plot-reading allowances.",
        15,
        slate,
    )
    txt(
        40,
        614,
        "Source: Trainer et al. (2019), Figures 7–8 and Table 3. Independent analysis by @moussan with GPT-6.",
        14,
        slate,
    )
    nodes.append("</g></svg>")
    Path("sensitivity.svg").write_text("\n".join(nodes) + "\n", encoding="utf8")


if __name__ == "__main__":
    draw(sys.argv[1] if len(sys.argv) > 1 else None)
