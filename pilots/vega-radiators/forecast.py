"""Post-plan baseline design. A hypothetical simultaneous monochromatic null."""
import numpy as np
from scipy.special import j0
from solve import Config, S, save, color, radius, observables, B, W, MAS, K
from diagnostics import minimum

def design(scale,err):
    c=Config(scale=scale)
    t=np.linspace(800.,2400.,16001)
    star,ring,flux,_=observables(t,c)
    h=S['mean_amplitude']+2*S[err]
    d=star-h
    loss=h*flux-ring
    # Outer bounds over 0.1 K intervals.
    a,b=t[:-1],t[1:]
    mid=(radius(a,c)+radius(b,c))/2
    half=radius(a,c)-mid
    x=2*np.pi*MAS*B*1e6/K
    jmin=W@j0(x[:,None]*mid)-(W@x)*half
    loss_top=np.exp(np.log(.03)*(radius(b,c)/1000)**2)*np.maximum(0.,h-jmin)
    small,big=color(b,10.6),color(a,10.6)
    q=color(t,10.6)
    rows=[]
    for baseline in [2,4,6,8,10,12,14,16,18,20,22,24,26,28,30,40,60]:
        f=2*np.pi*baseline*MAS/10.6e-6
        tr=(1-j0(f*radius(t,c)))/2
        low=np.maximum(0.,(1-j0(f*mid)-f*half)/2)
        def ratio(num,den,cold_count):
            # Fractional minimization. For any test level the differences
            # are linear in the mixture, whose extreme points suffice.
            level=0.
            for _ in range(25):
                cost=num-level*den
                i=np.argmin(cost[:cold_count])
                j=np.argmin(cost)
                new=(num[i]+num[j])/(den[i]+den[j])
                if abs(new-level)<1.e-13:
                    return new
                level=new
            raise ValueError('No convergence')
        feasible=ratio(d*q*tr,loss+d*q*(1-tr),2001)
        bound=ratio(d*small*low,loss_top+d*big*(1-low),2000)
        assert 0<bound<=feasible+1.e-10
        if baseline==4 and scale==1.:
            assert bound<=minimum(h,'null')['source_null']<=feasible+1.e-10
        rows.append(dict(scale=scale,error=err,baseline_m=baseline,
                         null_floor=bound,grid_example=feasible))
    return rows

if __name__=='__main__':
    rows=[]
    for e in ['diagonal','calibrators','night']:
        cases=[design(s,e) for s in [.75,1.,1.1]]
        for entries in cases:
            rows.extend(entries)
        scores=[(min(record['null_floor'] for record in r),r[0]['baseline_m']) for r in zip(*cases)]
        print(e,sorted(scores,reverse=True)[:3],'4 metres',scores[1])
    save('forecast',rows)
