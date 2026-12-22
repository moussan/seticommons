"""Post-scan diagnostics and independent linear algebra verification."""
from astropy.io import fits
from echo import load,save,mad,select,scores,W,LAGS
from scan import report,shuffled
import numpy as np
import csv

def residual(v,x,order):
    a=np.vander(x,order+1)
    return v-a@np.linalg.lstsq(a,v,rcond=None)[0]

def decay(flux,event):
    # Two shoulders surrounding the 40-minute window. Fit an exponential
    # component plus a constant, leaving out all seven scored samples.
    x=np.r_[np.arange(-10,-2),np.arange(5,13)]
    y=flux[event+20+x]
    fits=[]
    for tau in (2.,3.,5.,8.,12.,20.,30.):
        design=np.column_stack((np.ones(len(x)),np.exp(-x/tau)))
        a,b=np.linalg.lstsq(design,y,rcond=None)[0]
        if b<0:
            a,b=y.mean(),0.
        fits.append((np.linalg.norm(y-a-b*np.exp(-x/tau)),tau,a,b))
    err,tau,a,b=min(fits)
    return a+b*np.exp(-W/tau),tau*2

def run():
    data=load()
    t,c,g,p,s=data
    e=select(data)[0]
    rows=[]
    tests=[]
    with open('projections.csv') as f:
        reference=list(csv.DictReader(f))
    for label,x in [('score',p),('aperture',s)]:
        y,n,sh,seg=scores(x,e,g)
        sd=mad(np.diff(x)[g[:-1]&g[1:]])/np.sqrt(2)
        for degree in (1,2):
            check=[]
            for i,event in enumerate(e):
                template=residual(x[event+W],W,degree)
                unit=template/np.linalg.norm(template)
                observed=[]
                for lag in LAGS:
                    v=residual(x[event+lag+W],W,degree)
                    observed.append(v@unit/sd)
                check.append(observed)
                if degree==1:
                    target=event+20
                    block=x[target+W]
                    model,tau=decay(x,event)
                    j=block[2:4].mean()-block[:2].mean()
                    rows.append(dict(channel=label,cadence=c[event],minutes=40,
                        jump_ppm=1.e6*j/block[:2].mean(),score=observed[5],
                        predicted_decay_score=residual(model,W,1)@unit/sd,
                        decay_timescale_minutes=tau,
                        fraction=observed[5]/n[i]))
            check=np.array(check)
            if degree==1:
                archived=np.array([float(row[label]) for row in reference]).reshape(31,7).T
                assert np.max(abs(check-y))<1.e-7 and np.max(abs(check-archived))<1.e-7
                print(label,'max difference',np.max(abs(check-y)))
            else:
                seed=7401+len(tests)
                tests.append(dict(**report(check,shuffled(check,np.random.default_rng(seed)),
                                   LAGS,label+'_quadratic',seed),median_at_40=np.median(check[:,5])))
    with fits.open('au.fits') as f:
        for key in ('SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2'):
            channel=f[1].data[key].astype(float)
            assert np.all(np.isfinite(channel[g]))
            sd=mad(np.diff(channel)[g[:-1]&g[1:]])/np.sqrt(2)
            # Score ancillary measurements against the corrected flare shape.
            h=scores(p,e,g)[2]
            a=np.array([[residual(channel[i+lag+W],W,1)@u/sd for lag in LAGS]
                        for i,u in zip(e,h)])
            seed=7401+len(tests)
            tests.append(dict(**report(a,shuffled(a,np.random.default_rng(seed)),
                                           LAGS,key,seed),median_at_40=np.median(a[:,5])))
    save('diagnostics',tests)
    save('forty',rows)

if __name__=='__main__':
    run()
