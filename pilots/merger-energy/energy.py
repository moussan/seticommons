"""Extrema over the filled mass-spin polygons. Only ordinary floating point."""
import csv
import heapq
import itertools
from math import sqrt
from scipy.optimize import brentq
from contours import load,CENTERS

def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})

def g(a):
    return 1-sqrt((1+sqrt(1-a*a))/2)

def energy(p):
    return p[0]*g(p[1])

def U(p,e):
    return p[0]-e*energy(p)

def evolve(p,x,e):
    t=energy(p)
    mass=p[0]-e*x*t
    h=1-(1-x)*t/mass
    return mass,2*h*sqrt(max(0.,1-h*h))

def edges(p):
    p=[tuple(map(float,q)) for q in p]
    return list(zip(p,p[1:]+p[:1]))

def lerp(a,b,z):
    return a[0]+z*(b[0]-a[0]),a[1]+z*(b[1]-a[1])

def limits(edge,e):
    (a,s),(b,t)=edge
    m,M=min(a,b),max(a,b)
    l,h=g(min(s,t)),g(max(s,t))
    return m*(1-e*h),M*(1-e*l),l/(1-e*l),h/(1-e*h)

def split(edge):
    a,b=edge
    m=lerp(a,b,.5)
    return (a,m),(m,b)

def at(edge,u,e):
    a,b=edge
    if u==U(a,e):return a
    if u==U(b,e):return b
    z=brentq(lambda t:U(lerp(a,b,t),e)-u,0,1)
    return lerp(a,b,z)

def maximum(pre,post,e,tol=2.e-6):
    # At fixed U both extrema must be on the two boundaries.
    # Bound the possible U and T/U on each pair of segments.
    serial=itertools.count()
    jobs=[]
    best=-1.
    pair=None
    def offer(first,second):
        nonlocal best,pair
        l,h,qa,qb=limits(first,e)
        r,s,qc,qd=limits(second,e)
        if l>s or r>h:
            return
        ceiling=1-qc/qb
        if ceiling<=best:
            return
        a,b=sorted(U(p,e) for p in first)
        c,d=sorted(U(p,e) for p in second)
        lo,hi=max(a,c),min(b,d)
        # Endpoint overlap suffices for an attainable example. Only
        # enclosing intervals, not endpoint ranges, can exclude a pair.
        if lo<=hi:
            for u in (lo,hi):
                i=at(first,u,e)
                j=at(second,u,e)
                x=1-energy(j)/energy(i)
                if x>best:
                    best,pair=x,(i,j)
        if ceiling>best+tol:
            heapq.heappush(jobs,(-ceiling,next(serial),first,second,
                                 (qb-qa)/qb>(qd-qc)/qd))
    for p in edges(pre):
        for q in edges(post):
            offer(p,q)
    while jobs and -jobs[0][0]>best+tol:
        _,_,p,q,first=heapq.heappop(jobs)
        for part in split(p if first else q):
            offer(part if first else p,q if first else part)
        if next(serial)>2000000:
            raise RuntimeError("refinement budget exceeded")
    assert pair and best>0
    i,j=pair
    assert max(abs(a-b) for a,b in zip(evolve(i,best,e),j))<1.e-8
    return best,min(1.,best+tol),i,j

def altered(polys,scale=1.,move=0.):
    out={}
    for name,poly in polys.items():
        anchor=CENTERS[name]
        p=anchor+scale*(poly-anchor)
        p[:,1]+=move*(1 if name=='prediction' else -1)
        assert p[:,1].max()<1 and p[:,1].min()>0
        out[name]=p
    return out

def run():
    curves=load()
    rows=[]
    for label,scale,shift in [('nominal',1,0),('shrink',.90,0),('expand',1.1,0),
                              ('favor',1,.005),('oppose',1,-.005)]:
        polys=altered(curves,scale,shift)
        for name in ('late','peak'):
            for eta in (1.,.75,.5,.25,0.):
                lo,hi,i,j=maximum(polys['prediction'],polys[name],eta)
                rows.append(dict(test=label,ringdown=name,efficiency=eta,
                    feasible=lo,upper=hi,M_before=i[0],spin_before=i[1],M_after=j[0],
                    spin_after=j[1],export_over_mass=(i[0]-j[0])/i[0],
                    horizon_area_ratio=((j[0]-energy(j))/(i[0]-energy(i)))**2))
    save('bounds',rows)

if __name__=='__main__':
    run()
