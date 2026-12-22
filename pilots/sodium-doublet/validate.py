"""Second PDF reader, contrast inversion and exact independent rounding tails."""
import csv
from itertools import product
from math import prod,sqrt
import re
from subprocess import check_output
import numpy as np
from scipy.special import ndtr
from scipy.stats import norm
from source import read,article,save,Fit

def poppler():
    raw=check_output(['pdftotext','-f','15','-l','15','-layout',str(article()),'-']).decode()
    block=raw.split('Table 6. Measured')[1].split('MNRAS')[0]
    records=[]
    for line in block.splitlines():
        if line.count('±')!=6:
            continue
        name=line.split('−')[0].strip()
        data=re.findall(r'−(\d+\.\d+) ± (\d+\.\d+)',line)
        assert len(data)==4
        for method,start in [('weighted',0),('unweighted',2)]:
            records.append(Fit(name,method,*[float(v) for pair in data[start:start+2] for v in pair]))
    assert len(records)==20
    return records

def sensitivity(fits,z):
    with open('fits.csv') as f:
        rows=list(csv.DictReader(f))
    results=[]
    for p,r in zip(fits,rows[:20]):
        assert r['planet']==p.planet and r['method']==p.method
        # Extreme rounding configurations, including both limiting correlations.
        def margin(x):
            k=2*(1-x)
            def excess(i,j,l,m,rho):
                a=p.s2+i*.005
                b=k*(p.s1+j*.005)
                err=sqrt(max(0.,a*a+b*b-2*rho*a*b))
                return (p.d2+l*.005)-k*(p.d1+m*.005)-z*err
            return min(excess(*s) for s in product((-1,1),repeat=5))
        lo,hi=0.,1.
        for _ in range(52):
            mid=(lo+hi)/2
            if margin(mid)>0:
                hi=mid
            else:
                lo=mid
        assert abs(lo-float(r['fill_upper']))<1.e-9
        results.append(dict(planet=p.planet,method=p.method,grid_ceiling=lo,
                    bias_threshold_ppm=max(0.,margin(.75)/1.5)*10000,
                    excludes75=int(margin(.75)>0)))
    save('verification',results)

def exact(fits,z):
    with open('sensitivity.csv') as f:
        data=[r for r in csv.DictReader(f) if float(r['rho'])==0]
    lookup={p.planet:p for p in fits if p.method=='weighted'}
    rows=[]
    for row in data:
        p=lookup[row['planet']]
        q=float(row['passive_ratio'])
        f=float(row['true_fill'])
        inversion=row['test']=='inversion'
        k=1. if inversion else .5
        cut=z*(p.s2+k*p.s1+.005*(1+k))+.005*(1+k)
        # Integrate over the rounding cells of D1, condition on each cell,
        # and sum the D2 tail past the nearest admissible rounded value.
        n=int(np.ceil(11*p.s1*100))
        a=(round(100*p.d1)+np.arange(-n,n+1))/100.
        mass=ndtr((a+.005-p.d1)/p.s1)-ndtr((a-.005-p.d1)/p.s1)
        mu=q*(1-f)*p.d1
        if inversion:
            threshold=(np.ceil(100*(k*a-cut))-.5)/100
            tail=ndtr((threshold-mu)/p.s2)
        else:
            threshold=(np.floor(100*(k*a+cut))+.5)/100
            tail=ndtr((mu-threshold)/p.s2)
        rate=mass@tail
        trials=int(row['runs'])
        assert abs(float(row['rate'])-rate)<6*sqrt(rate*(1-rate)/trials)+2/trials
        rows.append(dict(planet=p.planet,passive_ratio=q,true_fill=f,
                         test=row['test'],rounded_probability=rate))
    save('analytic',rows)
    with open('families.csv') as f:
        for r in csv.DictReader(f):
            if float(r['rho'])!=0:continue
            m=[a['rounded_probability'] for a in rows if a['test']==r['test']
               and float(r['passive_ratio'])==a['passive_ratio']
               and float(r['true_fill'])==a['true_fill']]
            assert len(m)==10
            rate=1-prod(1-y for y in m)
            n=int(r['runs'])
            assert abs(float(r['any_rate'])-rate)<6*sqrt(rate*(1-rate)/n)+2/n
            print(r['passive_ratio'],r['true_fill'],r['test'],round(rate,7))
if __name__=='__main__':
    fits=poppler()
    assert fits==read()
    z=norm.isf(.0025)
    sensitivity(fits,z)
    exact(fits,z)
