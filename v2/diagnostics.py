from infer import *
import random,statistics
def summarize():
    pairs=[]
    for k,rs in itertools.groupby(read('pairs'),lambda r:r['kic']):
        rs=list(rs)
        pairs.append((k,{'5794240':'primary_short','11853905':'invalid_pair','5780885':'diagnostic_long'}[k],len(rs),sum(int(r['transit']) for r in rs),sum(int(r['shifted']) for r in rs),sum(int(r['max_low'])>=0 for r in rs),max(int(r['max_low']) for r in rs)))
    write('controls','kic status pairs positive shifted eligible max_low',pairs)
    observed={r['kic']:r for r in read('observed') if r['split']!='control'}
    events=collections.defaultdict(list)
    for r in read('triggers'):
        if r['kic'] in observed:events[r['kic']].append(r)
    write('flagged','kic dip_centers bright_centers first_bkjd last_bkjd max_center_deficit',[(k,len(rs),observed[k]['bright_centers'],rs[0]['bkjd'],rs[-1]['bkjd'],max(float(r['central_deficit']) for r in rs)) for k,rs in events.items()])
    dur=collections.defaultdict(lambda:[0,0])
    for r in read('duration'):
        g=dur[key(r)+(int(r['duration_bin']),)]
        g[0]+=int(r['n']);g[1]+=int(r['recovered'])
    write('duration_summary','area period scale hours_floor n always_hits rate', [(*k,n,t,t/n if n else '') for k,(n,t) in sorted(dur.items())])
    rows=collections.defaultdict(list)
    for r in read('draws'):rows[key(r)].append(r)
    out=[]
    for cell,rs in sorted(rows.items()):
        h=[sum(int(r['m'+str(i)]) for r in rs) for i in range(6)]
        n=sum(h)
        out.append((*cell,n,n-h[0],sum(int(r['anti_hits']) for r in rs) if cell[2]==1 else '',sum(h[3:])/n,
                    sum(h[m]*sum(math.comb(m,j)*.25**j*.75**(m-j) for j in range(3,m+1)) for m in range(6))/n))
    write('matched','area period scale n positive negative always_three independent_three',out)
    primary=collections.defaultdict(dict)
    for r in read('by_star'):
        if key(r)==(.01,20,1.):
            primary[r['kic']][r['model']]=float(r['recovery'])
            primary[r['kic']]['geometry']=float(r['geometry'])
    # Paired resampling keeps the two activation laws, geometry and the same window together.
    n=len(primary);rng=random.Random(28641);B=10000
    vectors=[]
    for r in primary.values():
        a,b,g=r['independent'],r['season'],r['geometry']
        vectors.append([a,b,a-b,g*a,g*b,g*(a-b)])
    boot=[[] for _ in range(6)]
    for _ in range(B):
        draw=rng.choices(vectors,k=n)
        for i,col in enumerate(zip(*draw)):boot[i].append(sum(col)/n)
    stats=[]
    for label,v,b in zip(['independent','season','difference','iso_independent','iso_season','iso_difference'],zip(*vectors),boot):
        b.sort()
        stats.append((label,n,statistics.mean(v),statistics.stdev(v),b[249],b[9749]))
    write('bootstrap','quantity n mean star_sd lower upper',stats)
    # Finite-draw bound for the *paired difference* by bounded independent draws
    h=rows[(.01,20,1.)]
    x=sum(int(r['m'+str(i)])*(1-.75**i-.25) for r in h for i in range(1,6))/(n*8192)
    rad=(1-.75**5-.25)*math.sqrt(math.log(40)/(2*n*8192))
    write('contrast','n mean lower_mc upper_mc',[(n,x,x-rad,x+rad)])
if __name__=='__main__':summarize()
