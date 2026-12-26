"""Fetch only the original development data or verify an already downloaded copy."""
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import urlopen
import hashlib, csv
import numpy as np
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'report'
OUT.mkdir(exist_ok=True)
URL={2:'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/225/9/table2&-out.max=unlimited&-out=KIC,KOI,Nt,Per,Depth,SNR&KOI=%3C200',
     3:'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/225/9/table3&-out.max=unlimited&-out=KOI,N,tn,O-C,e_O-C,f_O-C,TDV,e_TDV,f_TDV,TPV,e_TPV,f_TPV,Out,Over&KOI=%3C200'}
DIGEST={2:'d86d7fc7943466ce894f21fce4bfee684e40c46abd3deac6b0a9b67826999619',
        3:'7981a5f7375e8fcf433d51c2eb00209d85d3d18ff2ff3aee9a30fcefab2f4820'}

def dump(name,records):
    with (OUT/(name+'.csv')).open('w',newline='') as file:
        w=csv.DictWriter(file,list(records[0]),lineterminator='\n')
        w.writeheader()
        for rec in records:
            w.writerow({k:format(float(v),'.11g') if isinstance(v,(float,np.floating)) else v
                        for k,v in rec.items()})

def read(i):
    path=ROOT/'inputs'/f'table{i}.tsv'
    if path.exists():
        raw=path.read_bytes()
    else:
        with urlopen(URL[i],timeout=90) as handle:
            raw=handle.read(3000000)
    rows=[s for s in raw.decode().splitlines() if s.strip() and not s.startswith('#')]
    digest=hashlib.sha256(('\n'.join(sorted(rows[3:]))+'\n').encode()).hexdigest()
    if digest!=DIGEST[i]:
        raise ValueError('Recheck restricted query or table formatting before proceeding')
    ans=[{k:v.strip() for k,v in r.items()} for r in csv.DictReader([rows[0]]+rows[3:],delimiter='\t')]
    assert all(float(a['KOI'])<200 for a in ans)
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(raw)
    return ans

def sample():
    stars={float(a['KOI']):a for a in read(2)}
    allrows=read(3)
    assert Counter(float(a['KOI']) for a in allrows)==Counter({k:int(v['Nt']) for k,v in stars.items()})
    hits=Counter((float(a['KOI']),int(a['N'])) for a in allrows)
    kept=defaultdict(list)
    tally=Counter()
    for row in allrows:
        k,n=float(row['KOI']),int(row['N'])
        y,e=(float(row[j] or 'nan') for j in ('TPV','e_TPV'))
        if (y,e)==(10,10) or e<=0 or not np.isfinite([y,e]).all():
            tally['invalid']+=1
        elif hits[k,n]!=1 or row['f_TPV'] or int(row['Out']) or int(row['Over']):
            tally['flag_or_duplicate']+=1
        else:
            kept[k].append((n,y,e,float(row['tn'])))
            tally['usable']+=1
    data={}
    hosts=set()
    for k in sorted(kept):
        host=int(stars[k]['KIC'])
        good=Counter(n//32 for n,*_ in kept[k])
        if host in hosts or sum(m>=16 for m in good.values())<6:
            continue
        data[k]=np.array([r for r in sorted(kept[k]) if good[r[0]//32]>=16])
        hosts.add(host)
    counts=dict(rows=len(allrows),kois=len(stars),stars=len(set(a['KIC'] for a in stars.values())),
                **tally,searched=len(data),blocks=sum(len(set(v[:,0]//32)) for v in data.values()),
                retained=sum(map(len,data.values())))
    assert tuple(counts.values())[:3]==(25667,139,90)
    assert (counts['searched'],counts['blocks'],counts['retained'])==(36,433,11632)
    return data,counts
