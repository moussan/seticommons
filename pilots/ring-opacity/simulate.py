"""Bounds on the rejection rate, repeating the full search over viewing angles."""
import numpy as np
from belt import read, response, write, TARGET, solve

N = 100_000
rng = np.random.default_rng(22122026)
ids, b, _, _ = read()
angles, group = np.unique(b, return_inverse=True)
e = np.deg2rad(angles + .005)
v = 2/np.pi/np.tan(e)
k = response(e, np.deg2rad(np.arange(4501)*.02))
lipschitz = np.deg2rad(.01)/np.sin(e)
# Precompute a collection of valid upper bounds on area: single rows and
# pairs weighted to give equal cost at the two endpoint orientations.
cert = []
for i in range(len(e)):
    for j in range(len(e)):
        w = np.zeros(len(e))
        if i == j:
            w[i] = 1
        elif v[i] > 1 > v[j]:
            w[i] = (1-v[j])/(v[i]-v[j])
            w[j] = 1-w[i]
        else:
            continue
        cert.append(w / ((w @ k).min() - w @ lipschitz))
cert = np.array(cert)
assert np.all((cert @ k).min(axis=1) - cert @ lipschitz > 1-1e-11)


dual_pool, feasible_pool = [], []


def refine(d, reject, maybe):
    # Reuse proven inequalities and feasible designs between trials.
    idx = np.flatnonzero(maybe & ~reject)
    if not len(idx):
        return

    def apply(rows, designs, bounds):
        if len(designs):
            fits = np.zeros(len(rows),bool)
            for a in designs:
                fits |= np.all(d[rows] >= a+1e-10,axis=1)
            maybe[rows[fits]] = False
        if len(bounds):
            dd = np.where(np.isfinite(d[rows]),d[rows],1e6)
            assert all(1e6*w[w>0].min() > TARGET for w in bounds)
            reject[rows] |= (dd @ np.array(bounds).T).min(axis=1) < TARGET-1e-10

    apply(idx, feasible_pool, dual_pool)
    for _ in range(5):
        idx = idx[maybe[idx] & ~reject[idx]]
        if not len(idx) or len(dual_pool)+len(feasible_pool) >= 300:
            break
        for step in (.25,.02,.005):
            metrics,y,deg,x,_ = solve(e,d[idx[0]],step)
            if metrics[-2] > TARGET+1e-9 or metrics[-1] < TARGET-1e-9:
                break
        if metrics[-2] > TARGET+1e-9:
            a = response(e,np.deg2rad(deg[x>0])) @ x[x>0] * TARGET/x.sum()
            feasible_pool.append(a)
            apply(idx,[a],[])
        elif metrics[-1] < TARGET-1e-9:
            dual_pool.append(y)
            apply(idx,[],[y])
        else:
            break


def bracket(depth):
    # A successful dual certificate proves rejection of every mixture.
    # Finite large stand-ins for infinity only for computing cross products.
    costs = np.where(np.isinf(depth),1e6,depth) @ cert.T
    assert cert[cert>0].min()*1e6 > TARGET
    reject = costs.min(axis=1) < TARGET-1e-10
    # A feasible mixture of horizontal and vertical panels proves survival.
    # w = vertical area, 0 <= w <= TARGET. TARGET + (v-1)*w <= depth.
    bound = (depth-TARGET)/(v-1)
    lower = np.maximum(0, bound[:,v<1].max(axis=1))
    upper = np.minimum(TARGET, bound[:,v>1].min(axis=1))
    maybe = lower > upper-1e-10
    refine(depth,reject,maybe)
    assert np.all(~reject | maybe)
    return reject, maybe


def trial(area, vertical, natural, sigma, mode, resolution=1):
    # Simulate one effective minimum at each cut and wavelength, no radial search.
    el = np.deg2rad(b)
    shape = (1-vertical) + vertical * (2/np.pi)/np.tan(el)
    truth = np.exp(-natural / np.sin(el)) * (
        1-resolution + resolution*np.exp(-area*shape))
    counts = np.zeros(2, dtype=int)
    for _ in range(N//2000):
        if mode == 'independent':
            noise = rng.normal(size=(2000,len(b),2))
        elif mode == 'shared':
            noise = rng.normal(size=(2000,1,1))
        else:
            raise ValueError(mode)
        t = np.round(np.clip(truth[None,:,None]+sigma*noise,0,1),2)
        best = t.max(axis=2)
        by_angle = np.stack([best[:, group == i].max(axis=1) for i in range(len(e))],axis=1)
        with np.errstate(divide='ignore'):
            d = -np.log(np.maximum(0,by_angle-.025))
        lo, hi = bracket(d)
        counts += [lo.sum(),hi.sum()]
    return [area,vertical,natural,sigma,mode,resolution,N,*counts,*(counts/N)]


if __name__ == '__main__':
    # 80:20 horizontal to upright is close to the least constrained mixture.
    scenarios = [trial(a,.2,0,s,m) for s in (.005,.01,.02)
                 for m in ('independent','shared') for a in (.30,.25,.20)]
    scenarios += [trial(.30,w,0,.01,'independent') for w in (0,1)]
    scenarios += [trial(a,.2,n,.01,'independent') for a,n in
                  [(0,0),(0,.15),(.20,.02),(.25,.02),(.30,.02)]]
    scenarios += [trial(.3,.2,0,.01,'independent',f) for f in (.95,.90)]
    print('Additional certificates',len(dual_pool),len(feasible_pool))
    write('trials','true_area upright_share natural_normal_tau sigma noise actual_resolution '
          'N definite_rejections possible_rejections_including_definite rate_min rate_max',scenarios)
