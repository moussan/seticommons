"""Conditional angular-momentum test for the Vela pulsar, Python 3.12, SI."""
from math import pi,sqrt,sin,cos,hypot
from pathlib import Path
import csv
C=299792458.
G=6.67430e-11
GM_SUN=1.3271244e20
GM_EARTH=3.986004e14
EARTH=GM_EARTH/G
KPC=149597870700*648000000/pi
ROOT=Path(__file__).resolve().parent
# J0835-4510 only. Frequency in Hz, distance in kpc, h_sd and dual C21,C22.
# LVK 2501.01495 table 2 and 2111.13106 table 4. Do not combine rows.
O4A=(11.19,.28,3.41e-24,2.9e-24,4.1e-26)
PRIOR=(11.19,.28,3.41e-24,2.4e-24,3.7e-26)
EARLIER=(11.2,.28,3.4e-24,1.6e-23,8.8e-26)

def write(path,rows):
    with (ROOT/path).open('w',newline='') as h:
        w=csv.DictWriter(h,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in r.items()})

def moments(row=O4A,eta=.01,mass=.1,scale=2.,I=1.,dist=1.,gain=1.,star=1.4):
    f,d,h,u1,u2=row
    h*=sqrt(I)/dist
    d*=KPC*dist
    om=2*pi*f
    R=scale*(star*GM_SUN/om**2)**(1/3)
    M=mass*EARTH
    Q=sqrt(eta)*h*C**4*d/(4*G*om**2)
    lo=max(0.,1-(u1*gain/(4*h))**2/eta)
    hi=min(1.,(2*u2*gain/h)**2/eta)
    return om,R,M,Q,lo,hi

def trace_floor(D,E):
    u=max(D,E/sqrt(2))
    return 2*u-D+E*E/u

def row(label,release=O4A,**kw):
    om,R,M,Q,lo,hi=moments(release,**kw)
    T=M*R*R
    D=Q*sqrt(hi)
    E=4*Q*sqrt(1-hi)
    minimum=trace_floor(D,E)
    allowed=lo<=hi and T>=minimum
    # Relax planar moment P to T in the E^2/P term. Monotone in E and D.
    rms=(1+sqrt(2))*om*E/(2*sqrt(M*(T+D-E*E/T))) if allowed else None
    return dict(case=label,R_km=R/1000,mass_earth=M/EARTH,qmin=lo,qmax=hi,
                geometric_min_earth=minimum/R**2/EARTH if lo<=hi else None,
                geometry_pass=allowed,spin_speed_c=om*R/C,
                transverse_J=om*E if allowed else None,torque_scale_Nm=om**2*E if allowed else None,
                simple_min_c=om*E/(M*R*C) if allowed else None,
                rms_min_c=rms/C if allowed else None,
                relative_kinetic_min_J=.5*M*rms**2 if allowed else None)

def construct(q=.05,g=.45):
    # Uniform circulating ring in yz has Y=Z=gT/2. A fixed antipodal pair adds XZ.
    om,R,M,Q,lo,hi=moments()
    assert lo<q<hi
    T=M*R*R
    E=4*Q*sqrt(1-q)
    D=Q*sqrt(q)
    X=D+g*T/2
    Z=E*E/X
    pair=(X+Z)/T
    shell=1-pair-g
    assert shell>=0
    u=om*E/(g*M*R)
    c1=4*G*om*om*E/(C**4*O4A[1]*KPC)
    c2=2*G*om*om*D/(C**4*O4A[1]*KPC)
    assert c1<O4A[3] and c2<O4A[4]
    assert abs(((c1/4)**2+(2*c2)**2)/O4A[2]**2-.01)<1e-12
    return dict(q=q,ring=g,fixed_pair=pair,balanced=shell,unit_x=sqrt(X/(X+Z)),unit_z=sqrt(Z/(X+Z)),
                relative_ring_c=u/C,rms_c=sqrt(g)*u/C,peak_inertial_c=hypot(om*R,u)/C,
                C21=c1,C22=c2,internal_J=g*M*R*u,kinetic_relative_J=.5*g*M*u*u)

def main():
    cases=[row('reference'),row('orientation',PRIOR), row('earlier',EARLIER),
           row('distance-10%',dist=.9),row('distance+10%',dist=1.1),
           row('both thresholds+10%',gain=1.1),row('both thresholds-10%',gain=.9),
           row('half inertia',I=.5),row('double inertia',I=2),row('star 1.1 solar',star=1.1),
           row('star 2.2 solar',star=2.2),row('mass doubled',mass=.2),
           row('0.5 percent',eta=.005),row('2 percent',eta=.02)]
    radii=[row(str(i/100),scale=i/100) for i in range(100,301)]
    example=construct()
    assert cases[0]['rms_min_c']<example['rms_c']
    write('budget.csv',cases)
    write('radii.csv',radii)
    write('example.csv',[example])
    print(cases[0],example)
if __name__=='__main__':
    main()
