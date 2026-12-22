"""Look for the same positive delayed copy across multiple flare candidates."""
from itertools import permutations
from echo import load,save,select,scores,LAGS,W
import numpy as np

def shuffled(y,rng,n=50000):
    rows,cols=y.shape
    out=[]
    for start in range(0,n,1000):
        shifts=rng.integers(cols,size=(min(n-start,1000),rows,1))
        fake=y[np.arange(rows)[None,:,None],(shifts+np.arange(cols))%cols]
        out.append(np.median(fake,axis=1).max(axis=1))
    return np.concatenate(out)

def report(y,null,lags,label,seed):
    stat=np.median(y,axis=0)
    k=int(np.argmax(stat))
    over=int(np.sum(null>=stat[k]))
    return dict(test=label,events=len(y),best_minutes=2*lags[k],median_score=stat[k],
                seed=seed,trials=len(null),at_least=over,
                scan_tail=(over+1)/(len(null)+1),q99=np.quantile(null,.99,method='higher'))

def run():
    data=load()
    t,c,good,p,s=data
    e,j,v=select(data)
    assert (len(t),good.sum(),v.sum(),len(e))==(20076,17687,8558,7)
    early,late=np.array_split(e,2)
    thin=np.array([i for m,i in enumerate(e) if m==0 or i-e[m-1]>200])
    tests=[('primary',e,p,LAGS,W),('aperture',e,s,LAGS,W),('negative',e,p,-LAGS,W),
           ('first_four',early,p,LAGS,W),('last_three',late,p,LAGS,W),
           ('six_sigma',select(data,6)[0],p,LAGS,W),
           ('ten_sigma',select(data,10)[0],p,LAGS,W),('gap_200',thin,p,LAGS,W),
           ('short',e,p,LAGS,np.arange(-2,3)),('long',e,p,LAGS,np.arange(-3,6))]
    runs=[]
    for k,(label,events,flux,lags,w) in enumerate(tests):
        y,n,sh,seg=scores(flux,events,good,lags,w)
        seed=441420236+k
        null=shuffled(y,np.random.default_rng(seed))
        runs.append(report(y,null,lags,label,seed))
    save('checks',runs)
    y,n,sh,seg=scores(p,e,good)
    sap=scores(s,e,good)[0]
    neg=scores(p,e,good,-LAGS)[0]
    stat=np.median(y,axis=0)
    peak=stat.argmax()
    stats=[]
    detail=[]
    for k,lag in enumerate(LAGS):
        stats.append(dict(lag_minutes=2*lag,median_score=stat[k],
                   aperture_median=np.median(sap[:,k]),negative_median=np.median(neg[:,k]),
                   first_four=np.median(y[:4,k]),last_three=np.median(y[4:,k]),
                   positive=int((y[:,k]>0).sum()),median_projected_fraction=np.median(y[:,k]/n)))
        for i,event in enumerate(e):
            detail.append(dict(cadence=c[event],btjd=t[event],jump_mad=j[event],
                         norm=n[i],lag_minutes=2*lag,score=y[i,k],aperture=sap[i,k],
                         negative=neg[i,k],projected_fraction=y[i,k]/n[i]))
    save('scan',stats)
    save('projections',detail)
    # Under reassignment, each of the seven late windows gets one
    # distinct direct template. Scan all delays for every permutation.
    perms=np.array(list(permutations(range(len(e)))))
    mat=np.einsum('ij,lkj->ilk',sh,seg)
    perm_stat=np.median(mat[perms,np.arange(len(e))],axis=1)
    assert np.allclose(perm_stat[0],stat)
    save('assignment',[dict(lag_minutes=2*LAGS[peak],permutations=len(perms),
           same_lag_at_least=int((perm_stat[:,peak]>=perm_stat[0,peak]).sum()),
           best_lag_at_least=int((perm_stat.max(axis=1)>=perm_stat[0].max()).sum()),
           median_cosine=np.median((sh@sh.T)[np.triu_indices(len(e),1)]))])
    leave=[]
    for i in range(len(e)):
        sub=np.delete(y,i,axis=0)
        seed=41500+i
        leave.append(report(sub,shuffled(sub,np.random.default_rng(seed),20000),LAGS,
                            'drop_'+str(c[e[i]]),seed))
    save('leave_one_out',leave)
    print('Triggered cadences',c[e])

if __name__=='__main__':
    run()
