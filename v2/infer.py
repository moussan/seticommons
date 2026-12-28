"""Finite-sample inference from star-level injection counts. Python standard library."""
import csv,math,collections,itertools
def read(name):
    with open(name+'.csv') as stream:return list(csv.DictReader(stream))
def write(name,head,rows):
    with open(name+'.csv','w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split())
        for row in rows:w.writerow([format(x,'.10g') if type(x)==float else x for x in row])
def dist(q,f):
    p=[1.]
    for e in q:
        v=e*f
        p=[x*(1-v)+y*v for x,y in zip(p+[0.],[0.]+p)]
    return p
def cdf(q,f,y):
    # truncated Poisson-binomial recurrence
    p=[1.]+[0.]*y
    for e in q:
        v=e*f
        for j in range(y,0,-1):p[j]+=v*(p[j-1]-p[j])
        p[0]*=1-v
    return list(itertools.accumulate(p))
def upper(q,y,alpha=.04,natural=0):
    labels=[math.comb(y,j)*(1-natural)**j*natural**(y-j) for j in range(y+1)]
    def tail(f):return sum(a*b for a,b in zip(labels,cdf(q,f,y)))
    if tail(1)>alpha:return 1.
    l,h=0.,1.
    for _ in range(50):
        mid=(l+h)/2
        if tail(mid)>alpha:l=mid
        else:h=mid
    return h
def need(q,y):
    p=cdf(q,.1,y);v=.1*sum(q)/len(q)
    if not v:return 'NA'
    def tail(n):
        return sum(p[y-j]*math.comb(n,j)*v**j*(1-v)**(n-j) for j in range(min(y,n)+1))
    hi=1
    while tail(hi)>.04:hi*=2
    lo=-1
    while hi-lo>1:
        m=(lo+hi)//2
        if tail(m)>.04:lo=m
        else:hi=m
    return hi
def key(r):return float(r['area']),int(r['period']),float(r['scale'])
def main():
    det=[r for r in read('observed') if r['split']!='control']
    y=sum(int(r['dip_centers'])>0 for r in det)
    print(len(det),"targets,",y,"triggered")
    held={(key(r),r['kic']):r for r in read('held')}
    groups=collections.defaultdict(lambda:collections.defaultdict(list))
    for r in read('draws'):groups[key(r)][r['kic']].append(r)
    table=[];eff=[];cal=[];bins=[]
    for cell,stars in sorted(groups.items()):
        assert len(stars)==len(det)
        for model in ['always','independent','season']:
            weights={'always':[0]+[1]*5,'independent':[1-.75**m for m in range(6)],'season':[0]+[.25]*5}[model]
            def rate(rows):
                return sum(sum(float(r['m'+str(m)])*w for m,w in enumerate(weights)) for r in rows)/sum(int(r['n']) for r in rows)
            for j in range(4):
                rows=[rs[j] for rs in stars.values()]
                assert all(int(r['b_bin'])==j for r in rows)
                bins.append((*cell,model,j,rate(rows),sum(int(r['n']) for r in rows)))
            data=[]
            for k,rs in stars.items():
                n=sum(int(r['n']) for r in rs); assert n==8192
                geo=float(rs[0]['pgeo']);a=rate(rs)
                # Hoeffding, union bound over stars for one fixed cell
                rad=(weights[1] if cell[1]>=100 else max(weights))*math.sqrt(math.log(len(stars)/.01)/(2*n))
                b=max(0.,a-rad)
                h=held.get((cell,k))
                truth=int(h[model])/int(h['n']) if h else None
                data.append((a,b,geo,truth))
                eff.append((*cell,model,k,a,b,geo,geo*a,truth))
            for orient in ['transit','isotropic']:
                q=[];low=[];hq=[];hl=[];test=[];train=[]
                for a,b,geo,t in data:
                    z=geo if orient=='isotropic' else 1.
                    q.append(z*a);low.append(z*b)
                    if t is not None:hq.append(z*a);hl.append(z*b);test.append(z*t)
                    else:train.append(z*a)
                u=upper(low,y)
                table.append((*cell,model,orient,sum(q),sum(low),sum(q)/sum(d[2] for d in data) if orient=='isotropic' else '',upper(q,y,.05),u,upper(low,y,.04,.5),upper(low,0),need(low,y),need(low,0)))
                # Exact enumeration of Y conditional on the independent held-out empirical rates
                for f in [.1,.5,.9,1.]:
                    p=dist(test,f)
                    def coverage(v):
                        c=list(itertools.accumulate(dist(v,f)))
                        return sum(pr for pr,t in zip(p,c) if t>=.04)
                    cal.append((*cell,model,orient,f,len(test),sum(train)/len(train),sum(hq)/len(test),sum(test)/len(test),coverage(hl),coverage([sum(train)/len(train)]*len(test))))
    write('results','area period scale model orientation exposure lower_exposure transit_given_iso upper_nominal upper_safe assumed_half_natural assumed_all_natural extra_if_retained extra_if_zero',table)
    write('by_star','area period scale model kic recovery lower_recovery geometry joint held_fresh',eff)
    write('by_impact','area period scale model normalized_b_quartile recovery draws',bins)
    write('coverage','area period scale model orientation f n_hold train_mean hold_fit hold_fresh safe_coverage train_transfer_coverage',cal)
if __name__=='__main__':main()
