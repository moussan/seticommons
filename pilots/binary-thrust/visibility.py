"""Exploratory follow-up. How often is escape visible in a snapshot?"""
import numpy as np
from scipy.integrate import solve_ivp
from orbit import AU, PC, YEAR, TARGET, models, params, sphere, classify, save


def test(state, a, n, views, count):
    # Continue through the saddle. Stop if the point-mass approximation fails.
    R, v0, h, k = state
    f = a / params(state)[0]
    def rhs(t, y):
        r = y[:3]
        return np.concatenate((y[3:], n*f - r/(r@r)**1.5))
    def close(t, y):
        return np.linalg.norm(y[:3])-200*AU/R
    close.terminal = True
    close.direction = -1
    stop = 1e6*YEAR*v0/R
    times = (np.arange(count)+.5)*stop/count
    sol = solve_ivp(rhs, (0,stop), [1,0,0,h,k,0], method='DOP853', t_eval=times,
                    rtol=2e-11, atol=2e-13, events=close, max_step=.08)
    assert sol.success
    p,v = sol.y[:3],sol.y[3:]
    d = np.linalg.norm(p,axis=0)
    visible = d*R < PC
    radius2 = d[visible]**2
    speed2 = np.sum(v[:,visible]**2, axis=0)
    proj_r = np.sqrt(np.maximum(0, radius2-(views@p[:,visible])**2))
    proj_v2 = speed2-(views@v[:,visible])**2
    flag = speed2*d[visible] > 2
    projected = proj_r*proj_v2 > 2
    assert not np.any(projected & ~flag)
    return [len(d),visible.sum(),flag.sum(),projected.sum()]


if __name__ == '__main__':
    rows = []
    for name,state in models():
        for seed in (918, 919, 920, 921, 922):
            dirs = sphere(6,seed)
            for a in ((1e-11, TARGET, 1e-10) if seed == 918 else (TARGET,)):
                keep = classify(state,dirs,a)[0]
                for count,power in ([(100,8),(200,10)] if seed == 918 else [(100,8)]):
                    views = np.array(sphere(power,509)).T
                    events = np.array([test(state,a,n,views,count) for n in np.array(dirs).T])
                    for confined in (True,False):
                        group = events[keep==confined]
                        if not len(group):
                            continue
                        simulated, inside, flag, proj = group.sum(axis=0)
                        rows.append([name,seed,a,int(confined),len(group),count,len(views),simulated,
                                     inside,flag,proj,flag/inside,proj/(inside*len(views))])
    save('visibility','fit seed acceleration_m_s2 confined directions epochs views simulated_epochs '
         'within_1pc flags_3d flags_projected rate_3d rate_projected',rows)
