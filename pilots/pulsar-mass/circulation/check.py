"""Direct 3D summation with normalized mass, radius and angular speed."""
from balance import moments,construct,row,write,C
from math import sin,cos,hypot,sqrt,pi,fsum

def check():
    om,R,M,Q,_,hi=moments()
    S=M*R**2
    e=construct()
    g=e['ring']
    v=e['relative_ring_c']*C/(R*om)
    point=[(e['fixed_pair']/2,q*e['unit_x'],0.,q*e['unit_z'],0.,0.,0.) for q in (-1.,1.)]
    # The following orthonormal axes avoid intersections with the ring and the pair.
    for x,y,z in [(1/sqrt(3),1/sqrt(2),1/sqrt(6)),
                  (1/sqrt(3),-1/sqrt(2),1/sqrt(6)),(1/sqrt(3),0,-2/sqrt(6))]:
        for s in (-1.,1.):
            point.append((e['balanced']/6,s*x,s*y,s*z,0.,0.,0.))
    vals=[]
    for step in range(128):
        a=2*pi*step/128
        points=point[:]
        for k in range(64):
            b=2*pi*k/64+v*a
            points.append((g/64,0.,cos(b),sin(b),0.,-v*sin(b),v*cos(b)))
        assert abs(fsum(p[0] for p in points)-1)<1e-13
        assert max(abs(fsum(p[0]*p[j] for p in points)) for j in (1,2,3))<1e-13
        assert max(abs(x*x+y*y+z*z-1) for m,x,y,z,*_ in points)<1e-13
        # Inertial velocities expressed in body axes are Omega cross r plus u.
        jx=fsum(m*(y*uz-z*(uy+x)) for m,x,y,z,ux,uy,uz in points)
        jy=fsum(m*(z*(ux-y)-x*uz) for m,x,y,z,ux,uy,uz in points)
        jz=fsum(m*(x*(uy+x)-y*(ux-y)) for m,x,y,z,ux,uy,uz in points)
        rigid=fsum(-m*x*z for m,x,y,z,*_ in points)
        speed=sqrt(fsum(m*(ux*ux+uy*uy+uz*uz) for m,x,y,z,ux,uy,uz in points))
        khat=complex(cos(a),sin(a))
        zxy=[(m,complex(x,y)*khat,z) for m,x,y,z,*_ in points]
        first=sum(m*w*z for m,w,z in zxy)
        second=sum(m*w*w for m,w,z in zxy)
        assert abs(first-khat*4*Q*sqrt(1-e['q'])/S)<1e-12
        assert abs(second-khat**2*Q*sqrt(e['q'])/S)<1e-12
        assert abs(speed*om*R/C-e['rms_c'])<1e-12 and hypot(jx,jy)<1e-12
        assert abs(rigid*om*S+e['internal_J'])/e['internal_J']<1e-12
        vals.append((jz,abs(rigid),hypot(jx,jy)))
    assert max(x[0] for x in vals)-min(x[0] for x in vals)<1e-12
    print('128 steps, max relative transverse error',max(a[2]/a[1] for a in vals))
    # Numerical minimization after relaxing shape constraints on the planar moment.
    robust=row('base')['rms_min_c']
    sweep=[]
    for j in range(101):
        q=hi*j/100
        E=4*Q*sqrt(1-q)/S
        D=Q*sqrt(q)/S
        def bound(p):
            return om*R/C*E/2*sqrt(2/(p+D)+1/(1-p-E**2/p))
        lo,up=(1-sqrt(1-4*E**2))/2,(1+sqrt(1-4*E**2))/2
        for _ in range(88):
            l=(2*lo+up)/3
            r=(lo+2*up)/3
            if bound(l)<bound(r):
                up=r
            else:
                lo=l
        p=(lo+up)/2
        b=(1+sqrt(2))*om*R/C*E/(2*sqrt(1+D-E**2))
        assert bound(p)>=b-1e-14 and b>=robust-1e-14
        sweep.append(dict(q=q,analytic_floor_c=b,relaxed_numeric_floor_c=bound(p),planar_fraction=p))
    write('splits.csv',sweep)
    print('smallest numerical bound on grid',min(a['relaxed_numeric_floor_c'] for a in sweep))

if __name__=='__main__':
    check()
