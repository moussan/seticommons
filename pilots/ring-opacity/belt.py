"""Regenerate the F-ring constraints. Run in a separate output directory."""
import csv
import hashlib
from pathlib import Path
import subprocess
import urllib.request

import numpy as np
from scipy.optimize import linprog

SOURCE = 'https://arxiv.org/pdf/1102.5116v2'
DIGEST = 'ab02d00330f9851f36b30015aaf9d1f27fd7dc9bc34aedd31c401e3cafa32f47'
TARGET = 0.30
STEP = 0.02


def write(name, columns, rows):
    with open(name + '.csv', 'w', newline='') as f:
        tab = csv.writer(f, lineterminator='\n')
        tab.writerow(columns.split())
        for row in rows:
            tab.writerow([f'{v:.8f}' if isinstance(v, (float, np.floating)) else v for v in row])


def read():
    path = Path('hedman.pdf')
    if not path.exists():
        with urllib.request.urlopen(SOURCE, timeout=45) as f:
            data = f.read(4_000_000)
        assert hashlib.sha256(data).hexdigest() == DIGEST
        path.write_bytes(data)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    page = subprocess.check_output(['pdftotext', '-f', '39', '-l', '39', '-layout',
                                    str(path), '-']).decode()
    rows = [s.split() for s in page.splitlines()
            if len(s.split()) >= 5 and s.split()[2] in ('i', 'e') and 'T' in s.split()[4]]
    assert len(rows) == 36 and all(len(r) == 14 and 8 <= int(r[1]) <= 70 for r in rows)
    ids = np.array([r[0] + '-' + r[1] + r[2] for r in rows])
    assert len(set(ids)) == len(rows)
    angle, t1, t2, p1, p2 = np.array([[float(r[j]) for r in rows] for j in (5,9,10,11,12)])
    t = np.array([t1, t2]).T
    tau = np.array([p1, p2]).T
    assert (angle > 0).all() and (angle < 90).all() and (t >= 0).all() and (t < 1).all()
    return ids, angle, t, tau


def response(elev, tilt):
    # Uniform azimuth average of |cos(tilt) + cot(elev) sin(tilt) cos(azimuth)|.
    u = np.cos(tilt)
    v = np.sin(tilt) / np.tan(elev[:, None])
    ratio = np.clip(u / np.maximum(v, 1e-100), 0, 1)
    return np.where(u >= v, u, 2/np.pi * (np.sqrt(np.maximum(v*v-u*u, 0)) +
                                         u*np.arcsin(ratio)))


def caps(t, error=0.02, fraction=1):
    # Lower bound on true T, then allow uncovered light in the resolution element.
    low = np.max(t, axis=1) - (error + 0.005)
    return -np.log(np.maximum(0, 1 - (1-low)/fraction), where=(low > 1-fraction),
                   out=np.full(len(t), -np.inf))


def solve(elev, depth, step=STEP):
    keep = np.isfinite(depth)
    angles = np.linspace(0, np.pi/2, round(90/step)+1)
    A = response(elev[keep], angles)
    d = depth[keep]
    fit = linprog(-np.ones(len(angles)), A_ub=A, b_ub=d, method='highs')
    assert fit.success
    # Scale down any tiny primal infeasibility and normalize the dual independently.
    x = np.maximum(0, fit.x)
    x /= max(1, np.max((A @ x)/d)) * (1+1e-10)
    y = np.maximum(0, -fit.ineqlin.marginals)
    m = np.min(y @ A) - np.deg2rad(step/2)*(y @ (1 / np.sin(elev[keep])))
    assert m > 0
    y *= (1+1e-10)/m
    upper = y @ d
    assert x.sum() <= upper and np.all(A @ x <= d)
    single = np.min(d[:, None]/A, axis=0)
    weights = np.zeros(len(depth))
    weights[keep] = y
    metrics = [single[0], single[-1], np.min(2*d*np.sin(elev[keep])),
               single.max(), np.rad2deg(angles[single.argmax()]), x.sum(), upper]
    return metrics, weights, np.rad2deg(angles), x, single


if __name__ == '__main__':
    ids, b, t, tau = read()
    elev = np.deg2rad(b+0.005)
    stars = np.array([s.split('-')[0] for s in ids])
    rows = []

    def case(label, d, step=STEP):
        metrics, y, deg, x, single = solve(elev, d, step)
        rows.append([label, np.isfinite(d).sum(), *metrics,
                     'excluded' if metrics[-1] < TARGET else
                     'compatible_with_peak_caps' if metrics[-2] > TARGET else 'unresolved'])
        return y, deg, x, single

    d = caps(t)
    y, deg, x, single = case('primary', d)
    write('certificate', 'cut dual_weight weighted_cap',
          [(ids[i], y[i], y[i]*d[i]) for i in np.where(y > 0)[0]])
    write('mixture', 'tilt_deg effective_area', zip(deg[x > 0], x[x > 0]))
    write('orientation', 'tilt_deg single_tilt_area_cap',
          zip(deg[::25],single[::25]))
    for err in [0,.01,.03,.04,.05,.06,.08,.10]:
        case(f'error_{err:.2f}', caps(t,err))
    for f in [.95,.9,.85,.8,.75,.5,.25]:
        case(f'resolved_{f:.2f}', caps(t,fraction=f))
    for k, name in enumerate(('2.92','3.19')):
        case(f'only_{name}', caps(t[:, [k]]))
    for star in np.unique(stars):
        case('omit_'+star, np.where(stars == star, np.inf, d))
    case('finer_grid', d, STEP/4)
    extra = solve(np.deg2rad(b+.020),d)[0]
    rows.append(["angle_plus_0.020", np.isfinite(d).sum(), *extra,
                 "excluded" if extra[-1] < TARGET else "check_bounds"])
    write('limits','case finite_cuts horizontal vertical isotropic_normals best_single_grid tilt_deg '
          'mixture_feasible mixture_upper target_0.30', rows)
    print(len(d),len(np.unique(stars)), 'peak rounding gap', np.max(abs(t-np.exp(-tau))))
