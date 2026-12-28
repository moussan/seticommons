"""Cross-check raw detection and held-out coverage using fresh trials."""
from infer import *
from statistics import median
import random

def raw():
    # Independent reference, direct slicing by cadence numbers and fractional-depth sorting.
    gold={r['kic']:r for r in read('observed')}
    out=[]
    with open('series.dat') as f:
        for line in f:
            k,role,*_,n=line.split()
            v={}
            for _ in range(int(n)):
                c,t,x=next(f).split();v[int(c)]=float(x)
            good=dips=up=0
            for i in v:
                core=[v.get(j) for j in range(i-2,i+3)]
                if None in core:continue
                sides=[[v[i+j*d] for j in range(32,53) if i+j*d in v] for d in (-1,1)]
                if min(map(len,sides))<12:continue
                base=sum(map(median,sides))/2
                good+=1
                r=sorted(x/base for x in core)
                dips+=r[3]<=.995 and r[2]<=.993
                up+=r[1]>=1.005 and r[2]>=1.007
            assert (good,dips,up)==tuple(int(gold[k][a]) for a in ('eligible_centers','dip_centers','bright_centers')),k
            out.append((k,good,dips,up))
    write('reference','kic eligible dips inverted',out)

def wilson(p,n,z=1.95996398454):
    a=p+z*z/(2*n);b=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n));d=1+z*z/n
    return (a-b)/d,(a+b)/d

def trial():
    rng=random.Random(38491)
    bystar={r['kic']:r for r in read('by_star') if key(r)==(.01,20,1.) and r['held_fresh'] and r['model']=='independent'}
    held={r['kic']:r for r in read('held') if key(r)==(.01,20,1.)}
    assert bystar.keys()==held.keys()
    out=[]
    for model in ['independent','season']:
        rates={r['kic']:r for r in read('by_star') if key(r)==(.01,20,1.) and r['held_fresh'] and r['model']==model}
        n=4096
        # Randomize the order of the stored successes per star. Exchangeability
        # gives the same distribution as retaining original independent rows.
        counts=[0]*n
        masks=[]
        for k,r in rates.items():
            t=int(held[k][model])
            mask=[True]*t+[False]*(n-t);rng.shuffle(mask);masks.append(mask)
        for f in [.1,.5,.9,1.]:
            p=list(itertools.accumulate(dist([float(r['lower_recovery']) for r in rates.values()],f)))
            counts=[0]*n
            for mask in masks:
                for i,yes in enumerate(mask):counts[i]+=yes and rng.random()<f
            c=sum(p[j]>=.04 for j in counts)/n
            out.append((model,f,len(rates),n,c,*wilson(c,n)))
    write('trial_coverage','model f hold_stars trials coverage lower upper',out)
if __name__=='__main__':raw();trial()
