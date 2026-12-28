"""Recompute the audit's retrospective stress and future exposure boundary."""
from summarize import read,write
from math import prod,log,sqrt
def tail(q,f,n=0):
    v=[x*f for x in q];z=sum(v)/len(v);a=[x/(1-x) for x in v];b=z/(1-z)
    odds=sum(a)+n*b
    return prod(1-x for x in v)*(1-z)**n*(1+odds+(odds**2-sum(x*x for x in a)-n*b*b)/2)
def upper(q):
    if tail(q,1)>.04:return 1.
    l,h=0.,1.
    for _ in range(60):
        m=(l+h)/2
        if tail(q,m)>.04:l=m
        else:h=m
    return h
def weights(rho):
    if not rho:return [1-.75**m for m in range(6)]
    c=1/rho-1
    return [1-prod((.75*c+j)/(c+j) for j in range(m)) for m in range(6)]
def lower(xs,w,n):
    return [max(0,x-max(w)*sqrt(log(n/.01)/(2*8192))) for x in xs]
def main():
    stats=[]
    for scale in [1.,.75]:
        for rho in [0,.10]:
            w=weights(rho)
            rs=[r for r in read('long_only') if float(r['scale'])==scale]
            assert len(rs)==160
            means=[sum(w[j]*int(r['m'+str(j)]) for j in range(6))/8192 for r in rs]
            q=lower(means,w,160)
            stats.append(dict(scale=scale,rho=rho,min_hours=3,exposure=sum(means),low_exposure=sum(q),upper_aligned=upper(q),upper_iso=upper([x*float(r['pgeo']) for x,r in zip(q,rs)]),tail_at_tenth=tail(q,.1)))
    write('stress_check',stats)
    rs=[r for r in read('by_star') if (r['area'],r['period'],r['scale'],r['model'])==('0.01','20','1','independent')]
    assert len(rs)==160
    xs=[float(r['recovery']) for r in rs];g=[float(r['geometry']) for r in rs]
    out=[]
    for mode in ['fixed','recalibrated']:
        def evaluate(n):
            q=lower(xs,weights(0),160+(n if mode=='recalibrated' else 0))
            return tail([a*b for a,b in zip(q,g)],.1,n)
        l,h=0,10000
        while h-l>1:
            mid=(h+l)//2
            if evaluate(mid)>.04:l=mid
            else:h=mid
        assert evaluate(l)>.04>=evaluate(h)
        out.append(dict(mode=mode,extra=h,tail_previous=evaluate(l),tail_at_min=evaluate(h)))
    write('forecast_check',out)
if __name__=='__main__':main()
