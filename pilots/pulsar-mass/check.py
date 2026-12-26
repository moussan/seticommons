"""Independent numerical checks and single-harmonic comparison. No external data."""
from math import sqrt, pi, hypot, isclose
from random import Random
from analyze import ROWS, CAP, TARGET, cost, evaluate, write

# Table 2, O4a F-statistic, unrestricted dual harmonic C22 upper limits
# and printed p-values for the l=2, m=1,2 statistic (column @).
OTHER={'Crab': (8.8e-27,.19), 'Vela': (4.0e-26,.65)}

def constrained():
    results=[]
    for row in ROWS:
        v=evaluate(row)
        # The 2f power fraction q must be large enough to fit within CAP.
        m=v['unconstrained_min_earth_at_1pct']
        assert m<CAP<m*cost(0.)
        lo,hi=0.,1.
        for _ in range(70):
            q=(lo+hi)/2
            if cost(q)*m>CAP:
                lo=q
            else:
                hi=q
        c22=row[4]*sqrt(hi*TARGET)/2
        assert isclose(cost(hi)*m,CAP,rel_tol=2e-13)
        f_ul,p=OTHER[row[1]] if row[0]=='O4a' else (None,None)
        results.append(dict(release=row[0],star=row[1],mass_q_min=hi,
                            threshold_q_max=v['eta_2f']/TARGET,C22_min=c22,
                            ratio_Bayes=c22/row[6],ratio_F=c22/f_ul if f_ul else None,
                            p_F_dual=p))
    write('conflict.csv',results)

def checks():
    # Direct angular integration via Simpson's rule of squared polarizations
    # for unit C21 and C22. Include squared frequency after integration.
    n=4000
    a,b=0.,0.
    for j in range(n+1):
        x=2*j/n-1
        weight=(1 if j in (0,n) else 2 if j%2==0 else 4)/(3*n)
        a+=weight*(1-x*x)*(1+x*x)/4
        b+=weight*((1+x*x)**2+4*x*x)
    assert isclose(4*b/a,64.,rel_tol=1e-11)
    # Minimize the moment numerically across transverse variances by golden section.
    phi=(sqrt(5)-1)/2
    err=0.
    for i in range(1001):
        q=i/1000
        d,e=sqrt(q),4*sqrt(1-q)
        def sm(u):
            return 2*u-d+e*e/u
        l,r=d,16.
        for _ in range(85):
            x,y=r-phi*(r-l),l+phi*(r-l)
            if sm(x)<=sm(y):
                r=y
            else:
                l=x
        err=max(err,abs(sm((l+r)/2)-cost(q)))
        if i:
            assert cost(q)<cost((i-1)/1000)
        # Construct two weighted vectors (each split into an antipodal pair).
        u=max(d,e/sqrt(2))
        x,y,z=sqrt(u),sqrt(u-d),e/sqrt(u)
        assert abs(x*x-y*y-d)<1e-12 and abs(x*z-e)<1e-12
        assert abs(x*x+y*y+z*z-cost(q))<1e-12
    assert err<1e-11
    rng=Random(112719)
    # Check the bound against arbitrary positive distributions in a unit ball.
    worst=0.
    for _ in range(20000):
        t=xx=yy=xy=xz=yz=0.
        for j in range(6):
            x,y,z=(rng.gauss(0,1) for _ in range(3))
            m=rng.random()**(2/3)/(x*x+y*y+z*z)
            xx+=m*x*x
            yy+=m*y*y
            xy+=m*x*y
            xz+=m*x*z
            yz+=m*y*z
            t+=m*(x*x+y*y+z*z)
        d,e=hypot(xx-yy,2*xy),hypot(xz,yz)
        Q=hypot(d,e/4)
        worst=max(worst,Q*cost((d/Q)**2)/t)
    assert worst<=1+1e-12
    print(f'Power multiplier {4*b/a:.10g}, max cost error {err:.2g}, random max bound/trace {worst:.7f}')
    # Direct inversion in the first branch for verification of the Vela ceiling.
    v=evaluate(ROWS[1])
    scale=v['unconstrained_min_earth_at_1pct']/sqrt(TARGET)
    b=v['eta_2f']
    eta=b+((CAP/scale+sqrt(b))/(8*sqrt(2)))**2
    assert b/eta<8/9 and isclose(eta,v['max_eta_at_0p1_earth'],rel_tol=1e-13)
    print(f'Vela closed form ceiling for the example mass {100*eta:.7f}%')
    assert evaluate(ROWS[0])['sum_uncapped'] < TARGET
    assert evaluate(ROWS[1],radius=2)['min_earth_at_1pct'] < CAP < v['min_earth_at_1pct']

if __name__=='__main__':
    checks()
    constrained()
