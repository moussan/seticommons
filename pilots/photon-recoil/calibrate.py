"""Photon boundaries and added sideways acceleration in estimator space."""
import numpy as np
from recoil import disk,P,UNIT,Z,box_minimum
from data import read,save

def run():
    names,r,_,s,ha,hs=read()
    seed=221208
    rng=np.random.default_rng(seed)
    runs=100000
    noise=rng.standard_normal((runs,7,3))
    individual=[]
    trial=[]
    for mirror in (False,True):
        geom='flat' if mirror else 'redirect'
        b=disk(r)*P/UNIT
        factor=np.sqrt(2.) if mirror else 1.
        side=b*(4/(3*np.sqrt(3)) if mirror else 1.)
        width=ha+Z*(s+hs)
        for axis in (1,2):
            for scale in (1.,1.5):
                for extra in (0.,.25,1.,2.):
                    truth=np.zeros_like(s)
                    truth[:,0]=factor*side
                    truth[:,axis]=(1.+extra)*side
                    if not extra:
                        cost,_=box_minimum(truth,np.zeros_like(s),mirror)
                        assert np.allclose(cost,disk(r),rtol=1.e-12,atol=0.)
                    fake=2*ha*np.rint((truth+scale*s*noise)/(2*ha))
                    cost,_=box_minimum(fake,width,mirror)
                    flags=cost>disk(r)
                    # If all components of the true vector are in the box,
                    # rejecting a feasible photon model would be an error.
                    covered=(abs(fake-truth)<=width).all(axis=2)
                    if not extra:assert not (flags & covered).any()
                    common=dict(geometry=geom,axis='normal' if axis==2 else 'transverse',
                                noise_scale=scale,extra_fraction=extra,
                                trials=runs,seed=seed)
                    trial.append(dict(**common,any_rejected=int(flags.any(axis=1).sum()),
                            family_rate=flags.any(axis=1).mean(),
                            average_recovery=flags.mean(),box_coverage=covered.all(axis=1).mean()))
                    for name,n in zip(names,flags.sum(axis=0)):
                        individual.append(dict(**common,object=name,hits=n,rate=n/runs))
    save('trials',trial)
    save('power',individual)
if __name__=='__main__':
    run()
