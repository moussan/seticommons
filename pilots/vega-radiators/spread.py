"""Allow a different radius correction in [0.75,1.10] for every ring."""
import numpy as np
from scipy.special import j0
from solve import Config, S, save, color, radius, observables, B, W, MAS, K

def relaxation(step,ns):
    c=Config()
    t=np.arange(800.,2400.+step/2,step)
    factors=np.linspace(.75,1.1,ns+1)
    a,b=t[:-1,None],t[1:,None]
    lower=radius(b,c)*factors[:-1]
    upper=radius(a,c)*factors[1:]
    mid=(upper+lower)/2
    dr=(upper-lower)/2
    x=2*np.pi*MAS*B*1.e6/K
    jmin=sum(w*j0(z*mid) for z,w in zip(x,W))-(W@x)*dr
    jexact=sum(w*j0(z*upper) for z,w in zip(x,W))
    gmax=np.exp(np.log(.03)*(lower/1000)**2)
    gexact=np.exp(np.log(.03)*(upper/1000)**2)
    star=observables(t,c)[0]
    def solve(num,den):
        # One required half-cool component plus one free component.
        num,den=num.ravel(),den.ravel()
        n=int(200/step)*ns
        f=0.
        for _ in range(30):
            diff=num-f*den
            i=np.argmin(diff[:n])
            j=np.argmin(diff)
            value=(num[i]+num[j])/(den[i]+den[j])
            if abs(value-f)<1.e-12:
                return value
            f=value
        raise ArithmeticError
    rows=[]
    for baseline in [4,16,18,20,22,24]:
        z=2*np.pi*baseline*MAS/10.6e-6
        tl=np.maximum(0.,(1-j0(z*mid)-z*dr)/2)
        tx=(1-j0(z*upper))/2
        for e in ['diagonal','calibrators','night']:
            h=S['mean_amplitude']+2*S[e]
            d=star-h
            cost=gmax*np.maximum(0.,h-jmin)
            floor=solve(d*color(b,10.6)*tl,cost+d*color(a,10.6)*(1-tl))
            # Upper endpoints in scale and lower endpoints in T give real rings.
            q=d*color(a,10.6)
            trial=solve(q*tx,gexact*(h-jexact)+q*(1-tx))
            assert floor<=trial+1.e-10
            rows.append(dict(step_K=step,scale_intervals=ns,error=e,baseline_m=baseline,
                             null_floor=floor,grid_example=trial))
    return rows

if __name__=='__main__':
    low=relaxation(2.,70)
    high=relaxation(1.,140)
    for l,h in zip(low,high):
        assert l['null_floor']<=h['null_floor']+1.e-10
        assert l['grid_example']>=h['grid_example']-1.e-10
    save('spread',low+high)
