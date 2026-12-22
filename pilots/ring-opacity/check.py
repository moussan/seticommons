"""Independent integration, feasible design, dual check and noise stress tests."""
from statistics import NormalDist
import numpy as np
from scipy.integrate import quad
from belt import read, response, solve, caps, write

ids,b,t,tau = read()
el = np.deg2rad(b+.005)
assert np.all(np.exp(-tau-.005) <= t+.005)
assert np.all(np.exp(-tau+.005) >= t-.005)
d = caps(t)
a,bidx = [list(ids).index(s) for s in ['δVir-029i','αTrA-063i']]
assert np.allclose(t[[a,bidx]], [[.36,.32],[.82,.82]])
assert np.allclose(b[[a,bidx]], [2.38,74.19])
# Recompute these two caps directly and check the closed form by quadrature.
assert np.allclose(d[[a,bidx]],-np.log([.335,.795]))
def numerical(e,th):
    def f(phi):
        return abs(np.sin(e)*np.cos(th) + np.cos(e)*np.sin(th)*np.cos(phi))
    pts = [np.arccos(-np.tan(e)/np.tan(th))] if th > e else []
    return quad(f,0,np.pi,points=pts,epsabs=1e-13)[0]/(np.pi*np.sin(e))

tilts = np.deg2rad([0,2.38,5,15,17.16,30,50,75,89.98,90])
q = np.array([[numerical(e,t0) for t0 in tilts] for e in el])
diff = np.max(np.abs(response(el,tilts)-q))
assert diff < 1e-10
# No optimizer. Solve two equalities for a nearly flat and an upright population.
M = q[:,[1,-1]]
areas = np.linalg.solve(M[[a,bidx]],d[[a,bidx]])*(1-1e-9)
assert (areas > 0).all() and (M @ areas <= d).all()
# Check a rounded, slightly looser dual than the optimizer's. Use a fine grid.
w = np.array([.05429,.94698])
thetas = np.linspace(0,np.pi/2,900001)
pair = el[[a,bidx]]
floor = (w @ response(pair,thetas)).min()-np.deg2rad(.00005)*sum(w/np.sin(pair))
assert floor > 1
cap = w @ d[[a,bidx]]
assert areas.sum() < cap < .277
write('checks','quantity value',[
    ('channel_checks',t.size),('consistent_with_both_roundings',t.size),
    ('max_projection_error_times_1e15',diff*1e15),('area_nearly_flat',areas[0]),
    ('area_upright',areas[1]),('feasible_sum',areas.sum()),
    ('dual_floor',floor),('simple_upper',cap)])
# One-sided Gaussian union bound across 72 minima, conditional on this error model.
rows = []
for sigma in [.005,.01,.015,.02]:
    guard = NormalDist().inv_cdf(1-.05/t.size)*sigma
    m = solve(el,caps(t,guard))[0]
    rows.append((sigma,guard,m[-2],m[-1]))
write('guards','sigma added_one_sided_guard feasible_area upper_area',rows)
