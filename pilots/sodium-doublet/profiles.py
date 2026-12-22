"""Noiseless refitting of synthetic line shapes in dimensionless velocity."""
import numpy as np
from scipy.optimize import least_squares
from source import save

def gaussian(x,c,w):
    return np.exp(-.5*((x-c)/w)**2)

def fit(x,y):
    def residual(p):
        d,c,w=p
        return d*gaussian(x,c,w)-y
    candidates=[]
    for c in (-1.,0.,1.):
        opt=least_squares(residual,[1.,c,1.],bounds=([0.,-4.,.03],[3.,4.,6.]),
                          xtol=1.e-11,ftol=1.e-11,gtol=1.e-11)
        assert opt.success
        candidates.append((opt.cost,*opt.x,np.max(abs(opt.fun))))
    return min(candidates)

def experiment(step):
    x=np.linspace(-10,10,round(20/step)+1)
    nat=gaussian(x,0.,1.)
    rows=[]
    for ratio in (.1,.25,.5,1.,2.):
        for offset in (0.,.75):
            for f in (.5,.75):
                signal=nat-f*gaussian(x,offset,ratio)
                cost,d,c,w,dev=fit(x,signal)
                if ratio==1 and offset==0:
                    assert abs(d-1+f)<1.e-10 and dev<1.e-10
                rows.append(dict(width_ratio=ratio,offset=offset,
                    injected_peak_fraction=f,fitted_fill=1-d,
                    center_abs=abs(c),width=w,peak_abs_residual=dev))
    control=[]
    for tau in (.01,.1,1.,3.,10.,100.):
        d1=fit(x,-np.expm1(-tau*nat))[1]
        d2=fit(x,-np.expm1(-2*tau*nat))[1]
        control.append(dict(tau=tau,center_ratio=1+np.exp(-tau),fit_ratio=d2/d1))
    return rows,control

if __name__=='__main__':
    rows,control=experiment(.02)
    other,check=experiment(.01)
    for a,b in zip(rows+control,other+check):
        assert abs(a.get('fitted_fill',a.get('fit_ratio'))-b.get('fitted_fill',b.get('fit_ratio')))<1.e-5
    save('profiles',rows)
    save('passive',control)
