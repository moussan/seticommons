"""Independent checks using a continuous linear feasibility problem and CDF."""
import csv
import itertools
import numpy as np
from scipy.optimize import linprog
from scipy.special import owens_t
from scipy.stats import norm
from measure import save, flux, wind
from balance import W, DW, D, DD, P, DP, ACC, HLO, HHI, QTEST, rate, invert
from simulate import Z, SH, SD, analytic


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


k,om = flux(),wind()
ranges = {'OMNI_fixed':(om,om),'Ulysses_fixed':(W,W),
          'OMNI_stress':(.7*om,1.3*om),'Ulysses_range':(W-DW,W+DW)}
for h,x,w,a,p,g in itertools.product([1,1.15], [0,.15], [om,W], [0.,1.],
                                    [P-DP,P+DP], [-1,0,1]):
    assert abs(invert(rate(h,x,w,a,k,p,g),h,w,a,k,p,g)-x)<1e-12
# Solve for the allowed export interval without the discrete grid or
# the inversion function. Eliminate nuisance rates by
# keeping both extremal linear inequalities in (q,x).
rows=[]
for r in read('profile'):
    label = r['wind']
    w0,w1 = ranges[label]
    n,g = float(r['natural']),float(r['G_rate'])
    A = [[-1.,1.],[k*(P-DP),P-DP],[-k*(P+DP),-P-DP]]
    b = [0., D+DD-w0+ACC+g-(P-DP)*(1+k*(1+n)),
         w1-g-(D-DD)+(P+DP)*(1+k*(1+n))]
    bounds = [(max(0,HLO-1-n),HHI-1-n),(0,None)]
    def solve(obj,lim):
        result = linprog(obj,A_ub=A,b_ub=b,bounds=lim,method='highs')
        if result.status==2:
            return 'none'
        assert result.success
        return result.fun * (1 if max(obj)>0 else -1)
    qmax,xmax = solve([-1,0],bounds),solve([0,-1],bounds)
    limits = [(QTEST,QTEST),(0,None)]
    xlo,xhi = solve([0,1],limits),solve([0,-1],limits)
    for name,value in zip(['max_q','max_x','min_x_at_15','max_x_at_15'],[qmax,xmax,xlo,xhi]):
        if value=='none':
            assert r[name]=='none'
        else:
            assert -1e-8 <= value-float(r[name]) < .001001
    rows.append([label,n,g,qmax,xmax,xlo,xhi])
save('continuous','wind natural G_rate max_q max_x min_x_at_15 max_x_at_15',rows)
rho = -k*SH/np.hypot(SD/P,k*SH)
expected = norm.sf(Z)-2*owens_t(Z,np.sqrt((1-rho)/(1+rho)))
assert abs(expected-analytic(0,0,0,k,SH,SD))<1e-12
print('Independent reference false-alarm calculation',expected)
assert all(abs(float(r['fraction'])-float(r['analytic']))<.005 for r in read('trials'))
print('Single-channel 80% design threshold',QTEST*P/(Z+norm.ppf(.8)))
