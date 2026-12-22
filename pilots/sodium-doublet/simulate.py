"""Sampling experiments on paired fitted depths. Positive depths in percent."""
import numpy as np
from scipy.stats import norm
from screen import Z
from source import read,save

def run():
    seed=589059
    n=100000
    rng=np.random.default_rng(seed)
    designs=[r for r in read() if r.method=='weighted']
    nt=len(designs)
    s1=np.array([p.s1 for p in designs])
    s2=np.array([p.s2 for p in designs])
    amp=np.array([p.d1 for p in designs])
    a,b=rng.standard_normal((2,n,nt))
    rows=[]
    individual=[]
    for rho,scale in [(0.,1.),(-1.,1.),(.5,1.),(-1.,1.5)]:
        one=amp+scale*s1*a
        first=np.round(one,2)
        noise=scale*s2*(rho*a+np.sqrt(1-rho*rho)*b)
        for ratio,f in [(1.,0.),(1.,.5),(1.,.75),(2.,0.),(2.,.5),(2.,.75)]:
            true2=amp*ratio*(1-f)
            two=true2+noise
            second=np.round(two,2)
            for test,k,sign in [('inversion',1.,-1.),('exclude75',.5,1.)]:
                # Test the linear contrast directly, including noisy negatives.
                sd=s2+k*s1
                penalty=.005*(1+k)
                cut=penalty+Z*(sd+penalty)
                flags=sign*(second-k*first)>cut
                # Independent check using a Gaussian tail before printing.
                dev=scale*np.sqrt(s2**2+k*k*s1**2-2*k*rho*s2*s1)
                expected=norm.sf((cut-sign*(true2-k*amp))/dev)
                unrounded=sign*(two-k*one)>cut
                delta=np.abs(unrounded.mean(axis=0)-expected)
                assert np.all(delta<6*np.sqrt(expected*(1-expected)/n)+1/n)
                common=dict(rho=rho,sigma_scale=scale,passive_ratio=ratio,
                            true_fill=f,test=test,seed=seed,runs=n)
                total=int(np.any(flags,axis=1).sum())
                rows.append(dict(**common,families_flagged=total,
                                 any_rate=total/n,mean_per_planet=flags.mean()))
                for p,count,pr in zip(designs,flags.sum(axis=0),expected):
                    individual.append(dict(**common,planet=p.planet,hits=count,
                                           rate=count/n,continuous_rate=pr))
    save('families',rows)
    save('sensitivity',individual)

if __name__=='__main__':
    run()
