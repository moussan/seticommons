"""Reproduce the two-pulsar mass test. Python 3.12, standard library only."""
from math import sqrt, pi
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
G, C, GM_SUN, GM_EARTH = 6.67430e-11, 299792458., 1.3271244e20, 3.986004e14
KPC = 1000 * 149597870700 * 648000 / pi
ME = GM_EARTH / G
TARGET, CAP = 0.01, 0.1
# LVK arXiv:2501.01495 Table 2 and 2111.13106 Table 4, Bayesian rows.
# release, star, frot (Hz as printed), d (kpc), h_sd, unrestricted
# (C21,C22), orientation-restricted (C21,C22). Dimensionless strain.
ROWS = [
    ('O4a','Crab',29.95,2.00,1.43e-24,6.6e-26,5.4e-27,6.0e-26,4.5e-27),
    ('O4a','Vela',11.19,0.28,3.41e-24,2.9e-24,4.1e-26,2.4e-24,3.7e-26),
    ('2022','Crab',29.6,2.00,1.4e-24,7.9e-26,6.5e-27,6.2e-26,6.1e-27),
    ('2022','Vela',11.2,0.28,3.4e-24,1.6e-23,8.8e-26,0.8e-23,8.6e-26),
]

def cost(q):
    """Smallest trace divided by Q at a given fraction q of GW power at 2f."""
    return 8*sqrt(2*(1-q))-sqrt(q) if q <= 8/9 else 16/sqrt(q)-15*sqrt(q)

def minimum(a,b,scale,eta):
    """a,b are power ratios at the marginal thresholds. Scale is in Earth masses."""
    if eta==0:
        return 0.
    if eta>a+b:
        return float('inf')
    return scale*sqrt(eta)*cost(min(1., b/eta))

def evaluate(row, label='reference', restricted=False, gain=1., inertia=1.,
             distance=1., radius=1., star_mass=1.4, freq_scale=1., amp21=1.):
    release,star,f,d,h,c1,c2,x1,x2 = row
    if restricted:
        c1,c2=x1,x2
    # Vary I and d consistently in the spin-down normalization at fixed timing.
    om=2*pi*f*freq_scale
    d*=distance*KPC
    h*=sqrt(inertia)/distance
    a,b=(c1*gain*amp21/(4*h))**2,(2*c2*gain/h)**2
    R=radius*(GM_SUN*star_mass/om**2)**(1/3)
    Qsd=h*C**4*d/(4*G*om**2)
    scale=Qsd/(ME*R**2)
    floor=minimum(a,b,scale,TARGET)
    low,high=0.,min(1.,a+b)
    for _ in range(90):
        mid=(low+high)/2
        if minimum(a,b,scale,mid)<=CAP:
            low=mid
        else:
            high=mid
    s=dict(release=release,pulsar=star,case=label,eta_f=a,eta_2f=b,
           sum_uncapped=a+b,R_km=R/1000,speed_over_c=om*R/C,
           max_eta_at_0p1_earth=low,unconstrained_min_earth_at_1pct=scale*sqrt(TARGET))
    if TARGET>a+b:
        return dict(s,q_min=None,q_max=None,trace_kg_m2=None,
                    min_earth_at_1pct=None,R_needed_km_at_0p1_earth=None,
                    transverse_L_over_Iomega=None)
    q=min(1.,b/TARGET)
    Q=Qsd*sqrt(TARGET)
    return dict(s,q_min=max(0.,1-a/TARGET),q_max=q,trace_kg_m2=cost(q)*Q,
                min_earth_at_1pct=floor,R_needed_km_at_0p1_earth=R*sqrt(floor/CAP)/1000,
                transverse_L_over_Iomega=4*Q*sqrt(1-q)/(inertia*1e38))

def write(name, rows):
    with (HERE/name).open('w',newline='',encoding='utf-8') as out:
        w=csv.DictWriter(out,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:(format(v,'.11g') if isinstance(v,float) else v) for k,v in r.items()})

def tables():
    write('limits.csv',[evaluate(row,label,restricted) for row in ROWS
                        for label,restricted in [('reference',False),('orientation',True)]])
    stress=[('reference',{}),('limits+10%',dict(gain=1.1)),('limits-10%',dict(gain=.9)),
            ('I x0.5',dict(inertia=.5)),('I x2',dict(inertia=2.)),
            ('distance+10%',dict(distance=1.1)),('distance-10%',dict(distance=.9)),
            ('1.1 solar',dict(star_mass=1.1)),('2.2 solar',dict(star_mass=2.2)),
            ('half radius',dict(radius=.5)),('double radius',dict(radius=2.)),
            ('C21 limit x0.4',dict(amp21=.4)),
            ('joint relaxed',dict(inertia=.5,distance=1.1,gain=1.1,star_mass=2.2)),
            ('frequency-2%',dict(freq_scale=.98)),('frequency+2%',dict(freq_scale=1.02))]
    write('sensitivity.csv',[evaluate(row,label,**kw) for row in ROWS[:2] for label,kw in stress])
    v=evaluate(ROWS[1])
    scale=v['unconstrained_min_earth_at_1pct']
    write('splits.csv',[dict(q_2f=q,trace_over_Q=cost(q),min_earth=scale*cost(q),
                        f_pass=TARGET*(1-q)<=v['eta_f'],twice_f_pass=TARGET*q<=v['eta_2f']+1e-15)
                       for q in sorted([k/100 for k in range(101)]+[v['q_max'],8/9])])

if __name__=='__main__':
    tables()
