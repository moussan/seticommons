"""Cross-check the shifted polynomial and integrate directly in Cartesian space."""
import numpy as np
from scipy.integrate import solve_ivp
from orbit import models, params, sphere, classify, save, AU, YEAR, TARGET


def check_roots():
    rows = []
    for name, state in models():
        r, vc, h, k = state
        g, e0 = params(state)
        if name == 'K17':
            assert abs(r/AU-12947)<1 and abs(np.hypot(h,k)*vc-273)<1
            assert abs(np.sqrt(2)*vc-545)<1
        else:
            assert abs(np.hypot(h,k)*vc-280)<1 and abs(np.sqrt(2)*vc-554)<1
        dirs = sphere(10, 401)
        x,y,z = dirs
        u = 1+x
        du = h + h*x + k*y
        m2 = (k*z)**2
        for acc in [1e-11, 2e-11, TARGET, 4e-11, 6e-11, 1e-10]:
            f = acc/g
            energy = e0-f*x
            coeff = (du**2 + m2)/u - 2*energy*u - f*u*u
            ref = []
            for j in range(len(x)):
                roots = np.roots([f,2*energy[j],coeff[j],-m2[j]])
                ref.append(sum((abs(roots.imag)<1e-9) & (roots.real>u[j])) == 2)
            exact = classify(state, dirs, acc)[0]
            wrong = np.count_nonzero(ref != exact)
            rows.append([name, acc, len(x), sum(ref), wrong])
            assert wrong == 0
    save('roots','fit acceleration_m_s2 n confined disagreements', rows)


def trajectory(state, n, a, tol):
    r, vc, h, k = state
    f = a/params(state)[0]
    init = np.array([1.,0.,0.,h,k,0.])
    def derivative(t, s):
        p = s[:3]
        return np.concatenate((s[3:], f*n-p/(p@p)**1.5))
    def escape(t, s):
        return min(n@s[:3]-1/np.sqrt(f), n@s[3:])
    def close(t, s):
        return np.linalg.norm(s[:3])-200*AU/r
    escape.direction = 1
    close.direction = -1
    escape.terminal = close.terminal = True
    kyr = 1000*YEAR*vc/r
    if escape(0, init)>0:
        return 'escape', 0., 0.
    sol = solve_ivp(derivative, (0,1000*kyr), init, method='DOP853', rtol=tol,
                    atol=tol*.01, events=(escape,close), max_step=.08)
    assert sol.success
    p, v = sol.y[:3], sol.y[3:]
    E = .5*np.sum(v*v,axis=0)-1/np.linalg.norm(p,axis=0)-f*(n@p)
    drift = np.max(abs(E-E[0]))
    assert drift < 2e-7
    status = 'escape' if sol.t_events[0].size else 'close' if sol.t_events[1].size else 'timeout'
    return status, sol.t[-1]/kyr, drift


def integrate():
    cases, summaries = [], []
    dirs = sphere(6, 918)
    for name, state in models():
        for a in (1e-11, TARGET, 1e-10):
            conf = classify(state, dirs, a)[0]
            records = []
            for i, n in enumerate(np.array(dirs).T):
                outcome, time, err = trajectory(state,n,a,2e-10)
                strict, t2, err2 = trajectory(state,n,a,2e-12)
                assert strict == outcome and abs(time-t2) < .005
                assert not (conf[i] and outcome=='escape')
                records.append([outcome, t2, err2, abs(time-t2)])
                cases.append([name,a,i,int(conf[i]),outcome,t2,err2,abs(time-t2)])
            outcomes = np.array([row[0] for row in records])
            counts = [np.sum((outcomes==o) & (conf==c))
                      for c in (True,False) for o in ('escape','close','timeout')]
            summaries.append([name,a,len(conf),conf.sum(),*counts,
                              max(row[2] for row in records), max(row[3] for row in records)])
    save('paths','fit acceleration_m_s2 sobol_index confined stop kyr drift delta_kyr',cases)
    save('checks','fit acceleration_m_s2 n confined confined_escape confined_close confined_timeout '
         'open_escape open_close open_timeout max_drift max_delta_kyr', summaries)


if __name__ == '__main__':
    check_roots()
    integrate()
