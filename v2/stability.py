"""Post-freeze sensitivity to exchangeable activity and calibration seeds."""
from infer import *
import statistics
def weights(rho):
    if rho==0:return [1-.75**j for j in range(6)]
    if rho==1:return [0]+[.25]*5
    k=1/rho-1
    return [1-math.prod((.75*k+j)/(k+j) for j in range(m)) for m in range(6)]
def hist(row):return [int(row['m'+str(j)]) for j in range(6)]
def evaluate(h,w):return sum(x*y for x,y in zip(h,w))/8192
def critical(q,f):
    p=list(itertools.accumulate(dist(q,f)))
    return sum(t<.04 for t in p)-1
def run():
    base={};roles={};geom={}
    for r in read('draws'):
        if key(r) not in [(.01,20,1),(.01,100,.75)]:continue
        k=r['kic'];roles[k]=r['split'];geom[k]=float(r['pgeo']) if int(r['period'])==20 else geom.get(k,0)
        t=(k,int(r['period']),0)
        base[t]=[a+b for a,b in zip(base.get(t,[0]*6),hist(r))]
    n=len(roles);y=len(read('flagged'))
    rows=[]
    for rho in [0,.1,.25,.5,.75,1]:
        w=weights(rho)
        rad=max(w)*math.sqrt(math.log(n/.01)/(2*8192))
        for mode in ['transit','isotropic']:
            q=[];low=[]
            for k in roles:
                z=geom[k] if mode=='isotropic' else 1.
                a=evaluate(base[k,20,0],w)
                q.append(z*a);low.append(z*max(0,a-rad))
            rows.append((rho,mode,sum(q)/n,sum(q),sum(low),upper(low,y),need(low,y)))
    write('correlation','rho orientation mean exposure lower_exposure upper_safe extra_if_retained',rows)
    for r in read('replicates'):
        base[r['kic'],int(r['period']),int(r['seed'])]=hist(r)
    assert len(base)==n*18 and all(sum(h)==8192 for h in base.values())
    out=[]
    for P,model,w in [(20,'independent',weights(0)),(20,'rho_half',weights(.5)),(20,'season',weights(1)),(100,'always',[0]+[1]*5)]:
        rad=max(w)*math.sqrt(math.log(n/.01)/(2*8192))
        scores={(k,s):evaluate(base[k,P,s],w) for k in roles for s in range(9)}
        for seed in range(9):
            tr=[scores[k,seed] for k in roles if roles[k]=='train']
            held=[k for k in roles if roles[k]=='hold']
            lo=[max(0,scores[k,seed]-rad) for k in held]
            truth=[sum(scores[k,s] for s in range(9) if s!=seed)/8 for k in held]
            u=upper([max(0,scores[k,seed]-rad) for k in roles],y)
            for step in range(1,101):
                f=step/100
                actual=dist(truth,f)
                for name,rates in [('conservative',lo),('transfer',[statistics.mean(tr)]*len(held))]:
                    b=critical(rates,f)
                    coverage=sum(actual[b+1:])
                    out.append((P,model,seed,f,name,b,coverage,u,statistics.mean(tr),statistics.mean(truth)))
    write('stability','period model seed f method reject_through coverage all_star_upper train_mean held_reference',out)
    summary=[]
    for group in sorted(set((r[0],r[1],r[3],r[4]) for r in out)):
        subset=[r for r in out if (r[0],r[1],r[3],r[4])==group]
        cuts=collections.Counter(r[5] for r in subset)
        rates=[r[6] for r in subset];ups=[r[7] for r in subset]
        summary.append((*group,' '.join(f'{k}x{v}' for k,v in sorted(cuts.items())),min(rates),max(rates),sum(a<.95 for a in rates),min(ups),max(ups)))
    write('seed_summary','period model f method critical_counts min_coverage max_coverage below_95 min_upper max_upper',summary)
if __name__=='__main__':run()
