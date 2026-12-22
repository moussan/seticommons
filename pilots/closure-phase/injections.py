"""Synthetic confusion exercise. The observed star is not reused as artificial noise."""
import numpy as np
from scipy.spatial import cKDTree
from model import predict, delta, save, CUT, FLOOR, ERR
from scan import STAR, safe, v2

N = 4096
angles = np.arange(3600)*np.pi/1800
rng = np.random.default_rng(250528)
rows = []
for f in [.001,.003,.005,.01]:
    # Keep the generating direction on the same grid as the search.
    templates = {mode:delta(predict(angles,f,kind=mode)[0],STAR)
                 for mode in ('pair','companion','spot')}
    templates['star'] = np.zeros_like(templates['pair'])
    pos = rng.integers(len(angles),size=N)
    for dependence in ('independent','correlated'):
        z = rng.normal(size=(N,10,6))
        if dependence=='correlated':
            z = (z+rng.normal(size=(N,10,1)))/np.sqrt(2)
        for mult in (1,2):
            err = np.hypot(ERR,FLOOR*mult)
            tree = cKDTree((templates['pair']/err)[:,safe])
            for mode,temp in templates.items():
                obs = temp[pos]+z*err
                # Work in the phase chart centered on the disk. No branch crossings.
                assert np.max(abs(obs[:,6:][:,safe[6:]]))+np.max(abs(templates['pair'][:,safe])) < 180
                d = abs(obs/err)
                star_fails = d[:,safe].max(axis=1)>CUT
                matches = tree.query((obs/err)[:,safe],k=1,p=np.inf,
                                     distance_upper_bound=CUT)[0] <= CUT
                rows.append([f,mode,dependence,mult,N,star_fails.sum(),matches.sum(),
                             (star_fails & matches).sum(),
                             (d[:,v2].max(axis=1)>CUT).sum(),
                             (d[:,safe&~v2].max(axis=1)>CUT).sum()])
save('injections','flux truth noise floor_multiple n reject_star pair_fits '
     'reject_star_and_pair_fits reject_star_V2 reject_star_CP',rows)
