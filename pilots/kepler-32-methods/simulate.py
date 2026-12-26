"""Conditional simulations. Run with OPENBLAS_NUM_THREADS=1. No hidden test targets."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import beta, binom
from scipy.optimize import brentq
from catalogue import sample,dump
from detector import Detector, WORD
M=19999
R=4096
FLOOR=.20
AMP=.05
N=36
SEED=12262026

def shared(bank,count):
    return np.random.default_rng([SEED,bank,99]).standard_normal((32,count))

def noise(d,t,rng,calendar):
    # One AR process on actual orbit gaps, a shared calendar step and a coherent tone.
    n=d.n[:,None]
    m=calendar.shape[1]
    z=rng.standard_normal((len(n),m))
    rho=np.exp(-np.diff(d.n)/4.)
    for r,i in zip(rho,range(1,len(n))):
        z[i]=r*z[i-1]+np.sqrt(1-r*r)*z[i]
    bins=np.floor(t[:,3]/93).astype(int)
    assert bins.min()>=0 and bins.max()<len(calendar)
    wave=np.cos((2*np.pi/32)*n*rng.uniform(1.5,15,m)+rng.uniform(0,2*np.pi,m))
    # Marginal variance one in units of the quoted errors.
    return t[:,2,None]*(np.sqrt(.50)*rng.standard_normal(z.shape)+np.sqrt(.25)*z+
                          np.sqrt(.125)*calendar[bins]+.50*wave)

def host(item):
    i,t=item
    d=Detector(t)
    cand=[]
    for bank,count in ((0,M),(1,R)):
        rng=np.random.default_rng([SEED,bank,i])
        calendar=shared(bank,count)
        chunks=[]
        for start in range(0,count,512):
            Y=noise(d,t,rng,calendar[:,start:start+512])
            _,_,*results=d.evaluate(Y,FLOOR)
            values=[results[-2],results[-1]]
            if bank==1:
                ph=rng.integers(32,size=Y.shape[1])
                _,_,*inj=d.evaluate(Y+AMP*d.c[:,ph],FLOOR)
                values.extend(inj[-2:])
            chunks.append(np.array(values))
        cand.append(np.hstack(chunks))
    return tuple(cand)

def cp(x,n):
    return (0 if x==0 else beta.ppf(.025,x,n-x+1),
            1 if x==n else beta.ppf(.975,x+1,n-x))

def inversion(u,v):
    # Random nested subsets. The first k hosts form a uniform size-k subset.
    rng=np.random.default_rng([SEED,2])
    ix=rng.random((N,R)).argsort(axis=0)
    V=np.take_along_axis(v,ix,axis=0)
    U=np.take_along_axis(u,ix,axis=0)
    K=np.arange(N+1)
    zero=np.array([np.count_nonzero(~(V[:k].any(0)|U[k:].any(0))) for k in K])
    upper=np.ones(len(K))
    ok=zero<R
    upper[ok]=beta.ppf(1-.005/(N+1),zero[ok]+1,R-zero[ok])
    # Nonincreasing majorant valid even when a weak injection erases a false pass.
    major=np.maximum.accumulate(upper[::-1])[::-1]
    def fn(f):
        return binom.pmf(K,N,f)@major-.045
    top=1. if fn(1)>=0 else (0. if fn(0)<=0 else brentq(fn,0.,1.))
    return zero,upper,major,top

def main():
    data,_=sample()
    with ProcessPoolExecutor(max_workers=4) as pool:
        outputs=list(pool.map(host,enumerate(data.values())))
    cal=np.stack([x[0] for x in outputs])
    val=np.stack([x[1] for x in outputs])
    summary=[];hosts=[];steps=[]
    for j,gate in enumerate(['original','extra']):
        raw=cal[:,j].max(0)
        cut=max(FLOOR,np.sort(raw)[-200])
        u=val[:,j]>cut
        v=val[:,j+2]>cut
        zero,upper,major,top=inversion(u,v)
        hits=int(u.any(0).sum())
        x,y=cp(hits,R)
        record=dict(rule=gate,threshold=cut,train=M,train_above=sum(raw>cut),
                    checks=R,families_with_pass=hits,rate=hits/R,low=x,high=y,
                    any_pass_occupied=v.mean(),zero_event_ceiling=top)
        print(record,flush=True)
        summary.append(record)
        for k,(uk,vk) in enumerate(zip(u,v)):
            hosts.append(dict(koi=list(data)[k],rule=gate,trials=R,
                              false_pass=sum(uk),occupied_any_pass=sum(vk)))
        for k in range(N+1):
            steps.append(dict(rule=gate,occupied=k,zero_passes=zero[k],replicates=R,
                              cp_upper=upper[k],majorant=major[k]))
    dump('simulation',summary)
    dump('sim_hosts',hosts)
    dump('inversion',steps)

if __name__=='__main__':
    main()
