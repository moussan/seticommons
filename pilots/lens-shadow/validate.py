"""Independent forward projection and angular-noise stress tests."""
import numpy as np
from rays import save,locate,L
from shadow import threshold,RADII
from scipy.special import roots_legendre

def merged(mu,r,phi,R,d):
    # At fixed mu each ray removes an interval of axis angles modulo pi.
    intervals=[]
    for radius,az in zip(r,phi):
        size=R-d/mu
        if size<=radius:continue
        u=mu*np.sqrt(((size/radius)**2-1)/(1-mu**2))
        if u>=1:return 1.
        width=np.arcsin(u)
        left=(az-width)%np.pi
        right=left+2*width
        intervals.append((left,min(right,np.pi)))
        if right>np.pi:intervals.append((0.,right-np.pi))
    total=end=0.
    for x,y in sorted(intervals):
        total+=max(0.,y-max(end,x))
        end=max(end,y)
    return total/np.pi

def validate(b):
    mu,w=roots_legendre(2048)
    r=np.linalg.norm(b,axis=1)
    phi=np.arctan2(b[:,1],b[:,0])
    rows=[]
    for R in RADII:
        for margin in [0,10]:
            d=margin/L[4]
            alt=np.dot(w,[merged(m,r,phi,R,d) for m in (mu+1)/2])/2
            base=np.mean(1-threshold(b,R,d)[0])
            assert abs(base-alt)<.0001
            rows.append(dict(R_au=R,guard_mas=margin,axis_grid=base,interval_integral=alt))
    save('validation',rows)

def mock(b):
    n=200000
    rng=np.random.default_rng(37195)
    angle=rng.uniform(0,np.pi,size=(n,1))
    mu=rng.random((n,1))
    co,si=np.cos(angle),np.sin(angle)
    def rho(data):
        x,y=data[...,0],data[...,1]
        return np.hypot(x*co+y*si,(y*co-x*si)/mu)
    true=rho(b)
    assert true.min()>.1
    k=(true<=3).sum(axis=1)
    assert abs(np.mean(k>0)-.67218)<.004 and abs(np.mean(k>1)-.51961)<.004
    save('multiplicity',[dict(hits=j,trials=int((k==j).sum()),fraction=np.mean(k==j))
                         for j in range(b.shape[0]+1)])
    save('artifacts',[dict(q=q,clear=np.mean(k==0),false_pass_given_hit=np.mean(q**k[k>0]),
                       total_pass=np.mean(q**k),common_mode_pass=np.mean(k==0)+np.mean(k>0)*q)
                       for q in [0.,.01,.05,.1,.25]])
    rows=[]
    for mode in ['independent','shared']:
        for sigma in [1,3,10]:
            noise=rng.normal(size=(n,len(b) if mode=='independent' else 1,2))*sigma/L[4]
            data=b+noise
            assert np.linalg.norm(data,axis=-1).min()>.1+10/L[4]
            observed=rho(data)
            for R in [2,3,5]:
                hit=np.any(true<=R,axis=1)
                for guard in [0,10]:
                    veto=np.any(observed+guard/L[4]/mu<=R,axis=1)
                    fp=np.count_nonzero(veto & ~hit)
                    fn=np.count_nonzero(~veto & hit)
                    if guard:
                        # Any false veto must violate the assumed error budget.
                        assert np.all(np.max(np.linalg.norm(noise[veto & ~hit],axis=-1),axis=1)>guard/L[4])
                    rows.append(dict(errors=mode,sigma_per_axis_mas=sigma,R_au=R,guard_mas=guard,
                        true_clear=int((~hit).sum()),true_blocked=int(hit.sum()),false_veto=fp,
                        false_veto_rate=fp/(~hit).sum(),missed_veto=fn,missed_rate=fn/hit.sum(),
                        sensitivity=1-fn/hit.sum()))
    save('noise',rows)

if __name__=='__main__':
    b=locate()[1]/L[4]
    validate(b)
    mock(b)
