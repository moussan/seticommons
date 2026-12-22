"""One pre-specified CHIME Catalog 1 pairing test. No subsequent catalog is used."""
from collections import defaultdict
import csv, hashlib, json
from pathlib import Path
from urllib.request import urlopen
import numpy as np

URL='https://assets.chime-frb.ca/catalogs/catalog1/releases/210806.vFINAL/data/catalog1.210806.vFINAL.csv'
SHA='affd86573fee8fe94be9d0d85e73cc787fa260b2497ccec5d9d93e1d26610ed5'
B=99_999
SEED=20261221

def events():
    path=Path('chime.csv')
    if not path.exists():
        with urlopen(URL,timeout=60) as r:
            b=r.read(2_000_000)
        if hashlib.sha256(b).hexdigest()!=SHA:raise ValueError('Release changed')
        with path.open('xb') as f:f.write(b)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:raise ValueError('Incorrect input')
    grouped=defaultdict(list)
    with path.open(encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f):grouped[row['tns_name']].append(row)
    assert sum(map(len,grouped.values()))==600 and len(grouped)==536
    out=defaultdict(list)
    for name,rows in grouped.items():
        assert len({r['repeater_name'] for r in rows})==1
        row=min(rows,key=lambda r:(int(r['sub_num']),float(r['mjd_inf'])))
        source=row['repeater_name'].strip()
        if not source.startswith('FRB'):continue
        t,peak=float(row['mjd_inf']),float(row['peak_freq'])
        if np.isfinite([t,peak]).all() and t>0:
            out[source].append((t,name,peak,len(rows),int(row['excluded_flag'])))
    assert len(out)==18 and sum(map(len,out.values()))==62
    return {h:sorted(out[h]) for h in sorted(out)}

def scores(x):
    """Last dimension is detection order. First dimension of return is alignment."""
    centered=x-x.mean(axis=-1,keepdims=True)
    variance=(centered**2).mean(axis=-1)
    assert np.all(variance>0)
    terms=[]
    for start in (0,1):
        m=(x.shape[-1]-start)//2
        if m<2:continue
        p=centered[...,start:start+2*m].reshape(*x.shape[:-1],m,2)
        terms.append((p.mean(axis=-1)**2).mean(axis=-1)/variance)
    return np.stack(terms)

def save(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def analyze(data,mode,rng):
    parts,sim,detail=[],[],[]
    band=(405,795) if mode=='interior' else (400,801 if mode=='extend_edge' else 800)
    lengths=[]
    for name,rows in data.items():
        if mode=='omit_916' and name=='FRB20180916B':continue
        a=[r for r in rows if band[0]<=r[2]<=band[1] and (mode!='single' or r[3]==1)
           and (mode!='flag_zero' or r[4]==0)]
        if len(a)<4:continue
        f=np.array([r[2] for r in a])
        if np.ptp(f)==0:continue
        n=len(f)
        lengths.append(n)
        x=f if mode=='linear' else (1000/f)**2
        raw=scores(x)
        ix=int(np.argmin(raw))
        parts.append(raw[ix])
        permutations=rng.permuted(np.broadcast_to(x,(B,n)),axis=1)
        null=scores(permutations).min(axis=0)
        sim.append(null)
        gaps=np.diff([r[0] for r in a])*86400
        detail.append(dict(test=mode,source=name,events=n,min_gap_s=round(min(gaps),5),
                           gaps_below_one_second=int(sum(gaps<1)),start_index=ix,
                           pairs=(n-ix)//2,score_first=raw[0],score_second=raw[1] if len(raw)>1 else '',
                           score=raw[ix],null_median=float(np.median(null)),
                           source_tail=(1+int(sum(null<=raw[ix]+1e-12)))/(B+1),
                           ordered_burst_ids=' '.join(r[1] for r in a)))
    assert len(sim)>0
    observed=float(np.mean(parts))
    reference=np.mean(sim,axis=0)
    med=float(np.median(reference))
    lte=int(np.count_nonzero(reference<=observed+1e-12))
    return (dict(test=mode,sources=len(parts),events=sum(lengths),score=observed,
                 null_median=med,relative_to_median=observed/med,as_small=lte,
                 permutations=B,lower_tail=(1+lte)/(B+1)),detail,lengths)

def sensitivity(lengths,rng,trials=20_000):
    # Normalized delay x is uniform. Each emitted pair has x,1-x.
    # Independently lost pulses give geometric spacings between retained indices.
    # The unknown initial parity is random. The emitted frequency of each new
    # pair is independently drawn, even when both of its pulses are missed.
    def sequence(n,r):
        u=rng.uniform(size=(trials,n))
        if r==0:return u
        idx=np.zeros((trials,n),dtype=int)
        idx[:,0]=rng.integers(0,2,size=trials)
        idx[:,1:]=idx[:,0,None]+np.cumsum(rng.geometric(r,(trials,n-1)),axis=1)
        same=idx[:,1:]//2==idx[:,:-1]//2
        return np.column_stack([u[:,0],np.where(same,1-u[:,:-1],u[:,1:])])
    records=[]
    for r in (0.,1.,.75,.5,.25):
        vals=np.mean([scores(sequence(n,r)).min(axis=0) for n in lengths],axis=0)
        if r==0:cut=float(np.quantile(vals,.01))
        records.append(dict(model='complementary' if r else 'independent',retention=r or '',
                            trials=trials,median=float(np.median(vals)),benchmark_cut=cut,
                            below_cut=int(sum(vals<=cut)),share=float(np.mean(vals<=cut))))
    return records

if __name__=='__main__':
    data=events()
    modes=['primary','interior','single','omit_916','linear','flag_zero','extend_edge']
    summary,detail=[],[]
    for i,mode in enumerate(modes):
        result,individual,lens=analyze(data,mode,np.random.default_rng(SEED+i))
        if not i: lengths=lens
        summary.append(result)
        detail.extend(individual)
    save('results.csv',summary)
    save('sources.csv',detail)
    save('missing.csv',sensitivity(lengths,np.random.default_rng(SEED+100)))
    counts={k:len(a) for k,a in data.items()}
    Path('counts.json').write_text(json.dumps(counts,indent=2)+'\n')
