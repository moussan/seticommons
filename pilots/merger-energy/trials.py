"""Illustrative estimator-noise experiment. No posterior or strain simulations."""
import numpy as np
from scipy.stats import norm
from contours import CENTERS,load
from energy import save,evolve

def covariance(poly):
    # Integrate by splitting into signed triangles with a common origin.
    p=poly-poly.mean(axis=0)
    q=np.roll(p,1,axis=0)
    weight=p[:,0]*q[:,1]-p[:,1]*q[:,0]
    weight/=weight.sum()
    center=weight@(p+q)/3
    second=sum(w*(np.outer(a+b,a+b)+np.outer(a,a)+np.outer(b,b))/12
               for w,a,b in zip(weight,p,q))
    cov=(second-np.outer(center,center))*4/(-2*np.log(.1))
    assert min(np.linalg.eigvalsh(cov))>0
    return cov

def run():
    angle=np.arange(5000)*2*np.pi/5000
    ellipse=np.column_stack((4*np.cos(angle),.3*np.sin(angle)))
    assert np.allclose(covariance(ellipse),np.diag([16,.09])/(-2*np.log(.1)),rtol=1.e-6)
    cov={name:covariance(p) for name,p in load().items()}
    prior=np.array(CENTERS['prediction'])
    t=evolve(prior,.5,1.)-prior
    seed=150914
    rng=np.random.default_rng(seed)
    n=100000
    threshold=norm.isf(.01)
    rows=[]
    moments=[]
    for name,c in cov.items():
        sd=np.sqrt(np.diag(c))
        moments.append(dict(fit=name,sigma_mass=sd[0],sigma_spin=sd[1],corr=c[0,1]/sd.prod()))
    for name in ('late','peak'):
        total=cov['prediction']+cov[name]
        pre=rng.standard_normal((n,2))@np.linalg.cholesky(cov['prediction']).T
        post=rng.standard_normal((n,2))@np.linalg.cholesky(cov[name]).T
        for scale,error_factor in [(1.,1.),(.5,1.),(.25,1.),(1.,1.25)]:
            c=scale**2*total
            w=np.linalg.solve(c,t)
            w/=np.sqrt(w@c@w)
            noise=scale*error_factor*((post-pre)@w)
            for e,x in [(1.,0.),(1.,.5),(1.,.9),(.5,.5),(.5,.9)]:
                shift=w@(evolve(prior,x,e)-prior)
                rate=norm.sf((threshold-shift)/error_factor)
                hits=int((shift+noise>threshold).sum())
                assert abs(hits/n-rate)<6*np.sqrt(rate*(1-rate)/n)+1/n
                rows.append(dict(ringdown=name,quoted_scale=scale,true_over_quoted=error_factor,
                    efficiency=e,depletion=x,score_mean=shift,threshold=threshold,
                    expected_rate=rate,seed=seed,trials=n,hits=hits,simulated_rate=hits/n))
    save('moments',moments)
    save('trials',rows)
if __name__=='__main__':
    run()
