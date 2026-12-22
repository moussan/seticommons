"""Exploratory fixed-gain residuals after seeing the 40-minute maximum."""
import numpy as np
from echo import load,select,save,scores,LAGS

def fit(y,n):
    # Last axis indexes stellar flares. Allow either sign in the fit
    # so adding a common fraction cannot change the residual.
    f=y@n/(n@n)
    return f,np.sum((y-f[...,None]*n)**2,axis=-1)

def run():
    d=load()
    t,c,g,p,s=d
    e=select(d)[0]
    results=[]
    for label,x in [('corrected',p),('aperture',s)]:
        y,n,h,seg=scores(x,e,g)
        f,q=fit(y.T,n)
        k=int(np.argmax(np.median(y,axis=0)))
        assert LAGS[k]==20
        # Estimate scatter on negative-lag placements, using a different
        # sign of the time separation but the same template direction.
        neg=scores(x,e,g,-LAGS)[0]
        for j,control in enumerate((neg,y)):
            seed=44141+j
            rng=np.random.default_rng(seed)
            fake=control[np.arange(7),rng.integers(31,size=(100000,7))]
            sim,scatter=fit(fake,n)
            assert np.allclose(scatter,fit(fake+0.2*n,n)[1])
            exceed=int(np.sum(scatter>=q[k]))
            residual=y[:,k]-f[k]*n
            i=int(np.argmax(abs(residual)))
            results.append(dict(channel=label,background=['negative','positive'][j],
              lag_minutes=40,least_squares_fraction=f[k],residual_sum_sq=q[k],
              largest_residual_cadence=c[e[i]],largest_residual=residual[i],
              seed=seed,trials=len(fake),exceed=exceed,tail=(exceed+1)/(len(fake)+1),
              null_median=np.median(scatter),null_q99=np.quantile(scatter,.99)))
    save('gain',results)

if __name__=='__main__':
    run()
