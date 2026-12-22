"""Independent optimization over all efficiencies, including interior values."""
from math import cos, asin
from heapq import heappush,heappop
from itertools import count
from contours import load
from energy import save,edges,split,altered

def h(a):
    return cos(asin(a)/2)

def box(edge):
    (m,a),(n,b)=edge
    return min(m,n),max(m,n),h(max(a,b)),h(min(a,b))

def maximize(pre,post,mode,eps=1.e-5):
    # r=M_after/M_before is at least Hfactor_before/Hfactor_after.
    # For fixed masses both goals favor higher initial and lower final spin.
    work=[]
    counter=count()
    best=0.
    witness=None
    def offer(p,q):
        nonlocal best,witness
        m,M,f,F=box(p)
        n,N,k,K=box(q)
        rlo=max(n/M,f/K)
        if rlo>min(1.,N/m):
            return
        upper=1.-rlo*((1-K)/(1-f) if mode=='depletion' else 1.)
        if upper<=best:
            return
        for i in p:
            for j in q:
                a,b=h(i[1]),h(j[1])
                r=j[0]/i[0]
                if a<=r*b and r<=1:
                    frac=1-r*(1-b)/(1-a)
                    value=frac if mode=='depletion' else 1-r
                    if value>best:
                        best=value
                        witness=(i,j,frac,(1-r)/((1-a)*frac))
        if upper>best+eps:
            size1=(M-m)/m+(F-f)
            size2=(N-n)/n+(K-k)
            heappush(work,(-upper,next(counter),p,q,size1>=size2))
    for p in edges(pre):
        for q in edges(post):
            offer(p,q)
    while work and -work[0][0]>best+eps:
        _,_,p,q,first=heappop(work)
        for r in split(p if first else q):
            offer(r if first else p,q if first else r)
        if next(counter)>1500000:
            raise ArithmeticError('Subdivision budget')
    i,j,x,eta=witness
    assert 0<=eta<=1 and 0<=x<=1
    return dict(feasible=best,upper=best+eps,efficiency=eta,depletion=x,
                export_over_mass=1-j[0]/i[0],M_before=i[0],spin_before=i[1],
                M_after=j[0],spin_after=j[1])

if __name__=='__main__':
    curves=load()
    out=[]
    for test,scale in [('nominal',1.),('expand',1.1),('shrink',.9)]:
        shape=altered(curves,scale)
        for name in ('late','peak'):
            for mode in ['depletion','export']:
                r=maximize(shape['prediction'],shape[name],mode)
                out.append(dict(test=test,ringdown=name,objective=mode,**r))
                print(test,name,mode,r['feasible'],r['efficiency'],flush=True)
    save('envelope',out)
