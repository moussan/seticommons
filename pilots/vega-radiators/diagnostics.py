"""Post-plan forecast and planned synthetic tests. No new observations."""
import numpy as np
from scipy.special import j0
from solve import Config, S, save, color, radius, observables, B, W, MAS, K

c=Config()
t=np.linspace(800.,2400.,32001)
star,ring,flux,tr=observables(t,c)
r12=color(t,12.)
r10=color(t,10.6)
cool=t<=1000

def minimum(h,kind):
    # Minimize one response without constraining the other. The extreme
    # distributions are single cool points or equal-weight cool + hot pairs.
    d=star-h
    loss=h*flux-ring
    if kind=='null':
        num=d*r10*tr
        den=loss+d*r10*(1-tr)
    else:
        num=d*r12
        den=loss
    assert np.min(den)>0
    lo,hi=0.,max(num/den)+1
    for _ in range(55):
        alpha=(lo+hi)/2
        cost=num-alpha*den
        i=np.argmin(cost[cool])
        j=cool.sum()+np.argmin(cost[~cool])
        if cost[i]+min(cost[i],cost[j])<=0:
            hi=alpha
        else:
            lo=alpha
    if cost[i]<cost[j]:
        j=i
    f=2*d/(loss[i]+loss[j])
    sel=np.array([i,j])
    p=f*r12[sel].mean()
    n=f*(tr*r10)[sel].mean()/(1+f*((1-tr)*r10)[sel].mean())
    assert abs(hi-(n if kind=='null' else p))<1.e-9
    return dict(minimized=kind,cool_K=t[i],other_K=t[j],total_K_ratio=f,phot12=p,source_null=n)

def simulated_tests():
    # A 1 K continuous relaxation for the photometry-only test.
    # Work with intervals [a,b]. At positive contrast R12(b) is the
    # smallest possible color. J0 changes by at most the phase change.
    a=np.arange(800.,2400.)
    b=a+1
    mid=(radius(a,c)+radius(b,c))/2
    half=radius(a,c)-mid
    x=2*np.pi*MAS*B*1e6/K
    jmin=W@j0(x[:,None]*mid)-(W@x)*half
    gmax=np.exp(np.log(.03)*(radius(b,c)/1000)**2)
    rmin=color(b,12.)
    def reject(h,p):
        # A deliberately conservative veto. No veto if star alone fits K.
        out=[]
        for start in range(0,len(h),256):
            hh=h[start:start+256,None]
            pp=p[start:start+256,None]
            bound=(star-hh)*rmin-pp*gmax*np.maximum(0.,hh-jmin)
            ca=np.min(bound[:,:200],axis=1)
            cb=np.min(bound[:,200:],axis=1)
            check=(ca+np.minimum(ca,cb)>0) | (pp[:,0]<0)
            out.extend(check & (hh[:,0]<star))
        return sum(out)
    seed=47818
    rng=np.random.default_rng(seed)
    records=[]
    size=10000
    for frac in (0.,.5,1.):
        target=np.array([1000.,1882.75])
        w=np.array([frac,1-frac])
        _,j,g,_=observables(target,c)
        v=S['mean_amplitude']
        f=(star-v)/(w@(v*g-j))
        phot=f*(w@color(target,12))
        ev,ep=rng.standard_normal((2,size))
        for actual,assumed in [('diagonal','diagonal'),('calibrators','calibrators'),
                               ('night','diagonal'),('night','night')]:
            h=v+S[actual]*ev+2*S[assumed]
            p=phot+.05*ep+.10
            count=reject(h,p)
            records.append(dict(seed=seed,n=size,true_cool_share=frac,true_K_ratio=f,
                          true_phot12=phot,true_error=actual,test_error=assumed,
                          reject_half=count,allow_half=size-count))
    return records

if __name__=='__main__':
    rows=[]
    for err in ['diagonal','calibrators','night','shared']:
        h=S['mean_amplitude']+2*S[err]
        for kind in ['phot12','null']:
            rows.append(dict(error=err,**minimum(h,kind)))
    save('half',rows)
    save('trials',simulated_tests())
