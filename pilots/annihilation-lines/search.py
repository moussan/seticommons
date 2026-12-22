"""Signed, bin-integrated paired-line search in the two spectral wings."""
import csv
import numpy as np
from scipy.special import ndtr
from scipy.stats import norm
from spectrum import get

E,Y,ERR=get()
RED=E<505
BLUE=E>517
USE=RED|BLUE
R=np.where(abs(E-511)<4,1.,np.where(USE,0.,-2.))
REF=R@Y
assert REF>0 and R.sum()==0 and R@E==0
BETA=np.arange(72,121)/4000
P=8
N=100000

def save(name,rows):
    with open(name+'.csv','w',newline='') as file:
        w=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(x,'.10g') if isinstance(x,float) else x for k,x in r.items()})

def profiles(width=2.2,shift=0.,ratio=1.):
    g=np.sqrt((1+BETA)/(1-BETA))
    def gauss(center):
        t=E[None,:]-center[:,None]-shift
        sigma=width/np.sqrt(8*np.log(2.))
        return ndtr((t+.25)/sigma)-ndtr((t-.25)/sigma)
    return (gauss(511/g)+ratio*gauss(511*g))/(1+ratio)

def covariance(rho):
    return np.outer(ERR,ERR)*rho**abs(np.subtract.outer(np.arange(80),np.arange(80)))

def filters(lines,cov,degree,window=USE,positive=False):
    # Each row is a linear estimator with unit response to its template.
    weight=np.linalg.inv(cov[np.ix_(window,window)])
    if not positive:
        X=np.stack([(part*((E-511)/20)**k)[window] for part in (RED,BLUE)
                    if np.any(window & part) for k in range(degree+1)],axis=1)
        weight=weight-weight@X@np.linalg.solve(X.T@weight@X,X.T@weight)
    a=np.zeros_like(lines)
    a[:,window]=lines[:,window]@weight
    a/=np.sum(a*lines,axis=1)[:,None]
    if positive:
        assert a.min()>=0
    else:
        assert np.max(abs(a[:,window]@X))<1.e-7
    return a

def sd(a,cov):
    return np.sqrt(np.sum((a@cov)*a,axis=-1))

def interval(a,cov,z):
    # Solve A - qR + z sd(A - qR) = 0. Outside assumption R>0
    # no fractional upper bound is reported.
    assert REF>z*sd(R,cov)
    # Post-plan safeguard. Do not allow a deficit to yield a tighter
    # upper endpoint than the same measurement with zero fitted amplitude.
    A=max(0.,a@Y)
    lo,hi=0.,100.
    for _ in range(65):
        q=(lo+hi)/2
        if A-q*REF+z*sd(a-q*R,cov)>0:
            lo=q
        else:
            hi=q
    return max(0.,hi)

def run():
    rows=[]
    for label,width,shift,ratio,degree,rho in [
        ('primary',2.2,0,1,1,0),('narrow',1.8,0,1,1,0),
        ('wider',3,0,1,1,0),('shift_down',2.2,-.3,1,1,0),
        ('shift_up',2.2,.3,1,1,0),('red_heavy',2.2,0,.5,1,0),
        ('blue_heavy',2.2,0,2,1,0),('constant',2.2,0,1,0,0),
        ('quadratic',2.2,0,1,2,0),('correlated',2.2,0,1,1,.4),
        ('strong_correlation',2.2,0,1,1,.7)]:
        lines=profiles(width,shift,ratio)
        c=covariance(rho)
        a=filters(lines,c,degree)
        z=(a@Y)/sd(a,c)
        k=z.argmax()
        bound=np.array([interval(row,c,norm.ppf(1-.05/len(a))) for row in a])
        red=filters(lines,c,degree,RED)@Y
        blue=filters(lines,c,degree,BLUE)@Y
        rows.append(dict(case=label,width_keV=width,shift_keV=shift,blue_over_red=ratio,
                     degree=degree,rho=rho,signed_ratio=(a[P]@Y)/REF,
                     z_primary=z[P],upper95=interval(a[P],c,norm.ppf(.95)),
                     peak_beta=BETA[k],peak_z=z[k],both_positive=int(min(red[k],blue[k])>0),
                     simultaneous_upper95=max(bound),weakest_beta=BETA[bound.argmax()]))
        if label=='primary':
            pos=filters(lines,c,degree,BLUE,True)
            print('Reference / SE',REF/sd(R,c),'fixed blue only',interval(pos[P],c,norm.ppf(.95)))
            save('scan',[dict(beta=b,red_keV=511*((1-b)/(1+b))**.5,blue_keV=511*((1+b)/(1-b))**.5,
                signed_ratio=(a[i]@Y)/REF,se_over_ref=sd(a[i],c)/REF,z=z[i],
                red_ratio=red[i]/REF,blue_ratio=blue[i]/REF,simultaneous_upper=bound[i],
                positive_blue_upper=interval(pos[i],c,norm.ppf(.95))) for i,b in enumerate(BETA)])
    save('sensitivity',rows)

if __name__=='__main__':
    run()
