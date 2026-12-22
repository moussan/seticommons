"""Joint uncertainty in two positive depths. Avoid the noisy ratio statistic."""
import math
from statistics import NormalDist
from source import read,save

Z=NormalDist().inv_cdf(1-.05/20)
SCENARIOS=[
    # scenario, ratio ceiling, per-line bias in percentage points,
    # standard error multiplier, half rounding unit, error model
    ('baseline',2.,0.,1.,.005,'worst'),
    ('independent',2.,0.,1.,.005,'independent'),
    ('no_rounding',2.,0.,1.,0.,'worst'),
    ('looser_ratio',2.1,0.,1.,.005,'worst'),
    ('larger_errors',2.,0.,1.25,.005,'worst'),
    ('bias100ppm',2.,.01,1.,.005,'worst'),
    ('bias300ppm',2.,.03,1.,.005,'worst'),
    ('combined',2.1,.01,1.25,.005,'worst')]

def bound(d,s,b,t,bias,scale,h,model):
    """Lower endpoint for ratio of numerator to denominator."""
    a=d-h-bias
    c=b+h+bias
    u=(s+h)*scale
    v=(t+h)*scale
    if a<=Z*u:
        return 0.
    if model=='worst':
        return (a-Z*u)/(c+Z*v)
    # Independent errors only. Increasing k decreases the contrast.
    lo,hi=0.,a/c
    for i in range(70):
        k=(lo+hi)/2
        if a-k*c>Z*math.hypot(u,k*v):
            lo=k
        else:
            hi=k
    return lo

def analyze(fit,scenario):
    label,rmax,*err=scenario
    name,method,d,s,b,t=fit
    lower=bound(d,s,b,t,*err)
    reciprocal=bound(b,t,d,s,*err)
    upper=1./reciprocal if reciprocal else math.inf
    return dict(scenario=label,planet=name,method=method,ratio_min=lower,
                ratio_max=upper if reciprocal else 'unbounded',
                trigger=int(upper<1),envelope_failed=int(lower>rmax),
                fill_upper=1-lower/rmax if lower<=rmax else 'incompatible',
                reject_half=int(lower>rmax*.5),reject_three_quarters=int(lower>rmax*.25))

def run():
    rows=[]
    both=[]
    fits=read()
    for scenario in SCENARIOS:
        for i in range(0,len(fits),2):
            a,b=[analyze(p,scenario) for p in fits[i:i+2]]
            rows.extend([a,b])
            assert a['planet']==b['planet']
            assert not (a['envelope_failed'] or b['envelope_failed'])
            both.append(dict(scenario=scenario[0],planet=a['planet'],
                    either_method_ceiling=max(a['fill_upper'],b['fill_upper']),
                    trigger=a['trigger']*b['trigger'],
                    reject_half=a['reject_half']*b['reject_half'],
                    reject_three_quarters=a['reject_three_quarters']*b['reject_three_quarters']))
    save('fits',rows)
    save('stable',both)
    print('one-sided critical z',Z)

if __name__=='__main__':
    run()
