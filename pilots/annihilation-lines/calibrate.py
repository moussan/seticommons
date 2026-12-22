"""Conditional scan calibration and recovery under alternative noise models."""
from search import (profiles,covariance,filters,sd,REF,R,Y,ERR,E,BLUE,RED,
                    USE,BETA,P,N,save,interval)
import numpy as np
from scipy.stats import norm,chi2

def calibrate(rho,seed):
    c=covariance(rho)
    W=profiles()
    a=filters(W,c,1)
    sigma=sd(a,c)
    z=a@Y/sigma
    k=z.argmax()
    left=filters(W,c,1,RED)
    right=filters(W,c,1,BLUE)
    x=np.stack([RED,RED*(E-511),BLUE,BLUE*(E-511)],axis=1)[USE]
    local=np.linalg.cholesky(c[np.ix_(USE,USE)])
    x=np.linalg.solve(local,x)
    v=np.linalg.solve(local,Y[USE])
    resid=v-x@np.linalg.lstsq(x,v,rcond=None)[0]
    rng=np.random.default_rng(seed)
    chol=np.linalg.cholesky(c)
    maxima=[]
    both=[]
    # Same draws are reused to compare thresholds.
    for i in range(N//2000):
        trials=rng.standard_normal((2000,80))@chol.T
        stats=trials@a.T/sigma
        j=stats.argmax(axis=1)
        maxima.append(stats.max(axis=1))
        both.append(((trials*left[j]).sum(axis=1)>0)&((trials*right[j]).sum(axis=1)>0))
    maxima=np.concatenate(maxima)
    threshold=np.quantile(maxima,.99,method='higher')
    null=dict(rho=rho,seed=seed,n=N,best_beta=BETA[k],peak=z[k],exceed=int(sum(maxima>=z[k])),
              scan_p=(1+np.count_nonzero(maxima>=z[k]))/(N+1),critical=threshold,
              dual_pass=int(np.sum((maxima>threshold)&np.concatenate(both))),
              chi2=resid@resid,dof=len(v)-4,goodness_p=chi2.sf(resid@resid,len(v)-4),
              reference_snr=REF/sd(R,c))
    # Hold out a fresh simulation batch and vary line shape / speed.
    base=rng.standard_normal((20000,80))@chol.T
    results=[]
    for beta,width,ratio in [(.02,2.2,1),(.02,3.,1),(.02,2.2,2),(.029,2.2,1)]:
        if rho!=0 and (beta!=.02 or width!=2.2 or ratio!=1):
            continue
        true=profiles(width,0,ratio)[np.argmin(abs(BETA-beta))]
        for share in (0.,.05,.10,.15,.20):
            if share==0 and (beta!=.02 or width!=2.2 or ratio!=1):
                continue
            draw=base+share*REF*true
            scores=draw@a.T/sigma
            j=scores.argmax(axis=1)
            passed=((scores.max(axis=1)>threshold)&((draw*left[j]).sum(axis=1)>0)
                    &((draw*right[j]).sum(axis=1)>0))
            results.append(dict(rho=rho,beta=beta,width=width,blue_over_red=ratio,
                       injected_ratio=share,trials=len(draw),passed=int(passed.sum()),
                       near=int(sum(passed&(abs(BETA[j]-beta)<=.00100001)))))
    return null,results

if __name__=='__main__':
    nulls,tests=[],[]
    for i,rho in enumerate([0.,.4,.7]):
        n,t=calibrate(rho,8967+i)
        nulls.append(n)
        tests.extend(t)
    save('null',nulls)
    save('injections',tests)
