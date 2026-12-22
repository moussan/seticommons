"""Independent signal reconstruction by integrating around each ring.
No Bessel functions, linear program or temperature envelope used here.
"""
from math import radians,sqrt,pi,expm1,exp,log,cos,sin,fsum
from pathlib import Path
from scipy.integrate import quad
import csv

here=Path(__file__).resolve().parent
def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

base=[(float(r['baseline_m']),float(r['normalized_weight'])) for r in read(here/'weights.csv')]
summary=read(here/'summary.csv')[0]
limits=read('limits.csv')
points=read('witnesses.csv')
assert len(limits)==20 and abs(sum(w for b,w in base)-1)<1e-10
hc=6.62607015e-34*299792458/1.380649e-23*1.e6
mas=radians(1/3600000)

def ratio(w,t):
    return expm1(hc/(w*9550))/expm1(hc/(w*t))

def star(b,w,d):
    # Fourier transform of the projected chord lengths of a uniform disk.
    x=pi*b*d*mas*1.e6/w
    return 4/pi*quad(lambda a:cos(x*sin(a))*cos(a)**2,0,pi/2,epsabs=1.e-11)[0]

def circle(b,w,r):
    phase=2*pi*b*r*mas*1.e6/w
    return 2/pi*quad(lambda a:cos(phase*cos(a)),0,pi/2,epsabs=1.e-11)[0]

def null(r):
    phase=pi*4*r*mas*1.e6/10.6
    return 2/pi*quad(lambda a:sin(phase*cos(a))**2,0,pi/2)[0]

def verify(row):
    label=row['case']
    d={'smaller_star':3.182,'larger_star':3.222}.get(label,3.202)
    waves={'band_proxy':[1.94+.02*i for i in range(21)],'short_K':[2.09],
           'long_K':[2.15]}.get(label,[2.12])
    star_v=fsum(wt*star(b,w,d) for b,wt in base for w in waves)/len(waves)
    num=star_v
    den=1.
    dark=photo=shares=cold=0.
    bright=1.
    cut=float(label[3:]) if label.startswith('cut') else 1000.
    for part in points:
        if part['case']!=label:
            continue
        t,r,s=map(float,[part['kelvin'],part['radius_mas'],part['K_share']])
        scale={'inner':.75,'outer':1.10}.get(label,1.)
        assert abs(t-9550*sqrt(scale*d/(4*r)))<1.e-6
        shares+=s
        cold+=s*(t<=cut)
        area=s*float(row['total_K_ratio'])/ratio(2.12,t)
        for w in waves:
            k=area*ratio(w,t)*exp(log(.03)*(r/1000)**2)/len(waves)
            num+=k*fsum(wt*circle(b,w,r) for b,wt in base)
            den+=k
        dark+=area*ratio(10.6,t)*null(r)
        bright+=area*ratio(10.6,t)*(1-null(r))
        photo+=area*ratio(12.,t)
    assert abs(shares-1)<1.e-8 and abs(cold-float(row['cool_share']))<1.e-8
    assert cold-1.e-9<=float(row['upper_bound'])<cold+.0011
    for name,value in [('amplitude',num/den),('stellar_visibility',star_v),
                       ('phot12',photo),('source_null',dark/bright)]:
        assert abs(value-float(row[name]))<1.e-8,(label,name,value)
    z={'one_error':1,'three_errors':3}.get(label,2)
    e=label if label in ('calibrators','night','shared') else 'diagonal'
    assert abs(num/den-float(summary['mean_amplitude'])-z*float(summary[e]))<1.e-8
    assert label=='null_only' or photo<=.012+.05*z+1.e-8
    assert label=='phot_only' or dark/bright<=.002+.007*z+1.e-8
for row in limits:
    verify(row)
assert sum(r['case']=='primary' for r in limits)==1
assert float(limits[0]['upper_bound'])<.29
print('All 20 witness mixtures reconstructed by direct angular integration.')
