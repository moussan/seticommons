"""Fixed-force relative orbit. See METHODS.md for derivation and units."""
import csv
import numpy as np
from scipy.stats import qmc
from scipy.optimize import brentq

AU = 149597870700.
PC = 648000 * AU / np.pi
YEAR = 31557600.
GM = 1.3271244e20  # nominal solar mass parameter, SI
TARGET = 3e-11
# Kervella et al. 2017 Table B.1 differential components (pc, km/s)
# and text following Eq. 2 (total solar masses).
K = np.array([-.05622, -.00198, -.02785, -.099, .173, .187, 2.165])
ERR = np.array([.00089, .00089, .00002, .038, .027, .016, .008])


def snapshot(data):
    pos, vel, mass = data[:3] * PC, data[3:6] * 1000, data[6]
    r = np.linalg.norm(pos, axis=0)
    vc = np.sqrt(GM * mass / r)
    vr = np.sum(pos * vel, axis=0) / r
    vt = np.linalg.norm(np.cross(pos, vel, axis=0), axis=0) / r
    return r, vc, vr / vc, vt / vc


def revised():
    # Akeson et al. 2021 Tables 8,10. Use phase from the reported ratio
    # and velocities from the mass and semimajor axis. Proxima mass as in 2017.
    mass = 1.0788 + .9092 + .1221
    a, e = 8200 * AU, .497
    mean = -2 * np.pi * 278 / 511
    ecc = brentq(lambda x: x - e * np.sin(x) - mean, -2 * np.pi, 0.)
    d = 1 - e * np.cos(ecc)
    return a*d, np.sqrt(GM*mass/(a*d)), e*np.sin(ecc)/np.sqrt(d), np.sqrt((1-e*e)/d)


def sphere(power, seed):
    u, v = qmc.Sobol(2, scramble=True, seed=seed).random_base2(power).T
    x = 2*u - 1
    radius = np.sqrt(1 - x*x)
    return x, radius*np.cos(2*np.pi*v), radius*np.sin(2*np.pi*v)


def params(state):
    r, vc, h, k = state
    return vc**2 / r, 0.5*(h*h + k*k) - 1


def classify(state, directions, acc):
    """Exact radial confinement, and weaker closed-lobe sufficient test."""
    _, _, h, k = state
    g, e0 = params(state)
    x, y, _ = directions
    if acc == 0:
        return (np.broadcast_to(e0 < 0, np.broadcast(e0, x).shape),)*2
    f = acc/g
    # P(u0 + t) = f t^3 + b t^2 + c t + d
    b = 2*e0 + f*(3+x)
    c = 2*((f-1+h*h)*(1+x) + k*k + h*k*y)
    d = (h*(1+x) + k*y)**2
    disc = b*b-3*f*c
    t = (np.sqrt(np.maximum(disc, 0.))-b)/(3*f)
    within = (disc > 0) & (t > 0) & ((((f*t+b)*t+c)*t+d) < 0)
    closed = (f < 1) & (e0-f*x < -2*np.sqrt(f))
    assert np.all(~closed | within)
    return within, closed


def save(name, header, rows):
    with open(name+'.csv', 'w', newline='') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow(header.split())
        for row in rows:
            w.writerow([format(x, '.10g') if isinstance(x, (np.floating, float)) else x for x in row])


def models():
    return [('K17', snapshot(K)), ('A21', revised())]
