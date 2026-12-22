"""Independent vectorized audit of the specified local exploratory study."""
import csv, re, hashlib, collections
import pandas as pd
import numpy as np
from pathlib import Path
import sys

rows = []
sources = set()
with Path(sys.argv[1] if len(sys.argv)>1 else 'PEWDD.csv').open(encoding='utf-8-sig') as f:
    for i, row in enumerate(csv.DictReader(f), start=1):
        match=re.search(r'(\d+)\s*$',row['Gaia_designation'])
        if not match: continue
        key=match[1]
        sources.add(key)
        if int.from_bytes(hashlib.sha256(key.encode("ascii")).digest(),'big')%3 == 0: continue
        item = dict(index0=i-1, source=key, star=row['Star'],paper=row['Paper'],temperature=row['T_eff'])
        for x in ('Fe','Cr','Ni','O','S'):
            item[x] = row[f'log({x}/H(e))']
            item[x+'_err'] = row[f'log({x}/H(e))e']
            item[x+'_t'] = row[f'Sinking_time_{x}']
        rows.append(item)
frame=pd.DataFrame(rows)
print('all rows, usable IDs, pilot rows, pilot IDs, reserved IDs',i,len(sources),len(frame),frame.source.nunique(),len(sources)-frame.source.nunique())
for key in frame.columns[4:]:
    frame[key] = pd.to_numeric(frame[key], errors='coerce')
    frame.loc[~np.isfinite(frame[key]),key] = np.nan
def det(x):
    return frame[x].notna() & (frame[x+'_err']>0)
def lim(x):
    return frame[x].notna() & (frame[x+'_err']==-1)
def used(x):
    return det(x)|lim(x)
for x in 'Fe Cr Ni O S'.split():
    frame[x+'_det'] = det(x)
    frame[x+'_lim'] = lim(x)
    frame[x+'_use'] = used(x)
    frame[x+'_plus'] = (frame[x]+2*frame[x+'_err'].clip(lower=0)).where(used(x))
    frame[x+'_minus'] = (frame[x]-2*frame[x+'_err']).where(det(x))
valid = frame.temperature.between(0,20000,inclusive='neither')
print('selected temperature',valid.sum(),frame[valid].source.nunique())
print('Fe detection', (valid&det('Fe')).sum(), frame[valid&det('Fe')].source.nunique())
print('Cr detection without positive error', (valid&det('Fe')&frame.Cr.notna()&~used('Cr')).sum())
frame['nOS']=used('O').astype(int)+used('S').astype(int)
frame['errsum']=frame.Fe_err+frame.Cr_err.clip(lower=0)
eligible=frame[valid & det('Fe') & used('Cr')].copy()
print('eligible',len(eligible),eligible.source.nunique())
d=eligible.sort_values(['Cr_det','Ni_det','nOS','errsum','index0'],ascending=[False,False,False,True,True]).drop_duplicates('source').copy()
print('Cr,Ni,nOS',d.groupby(['Cr_det','Ni_det','Ni_lim','nOS']).size())
print('both Cr and Ni and O and S',len(d[d.Cr_det & d.Ni_det & d.O_use & d.S_use]))
print('temperatures and errors');print(d[['temperature','Fe_err','Cr_err','Ni_err','Fe_t','Cr_t','Ni_t']].describe().to_string())
ratios = dict(Cr=(18/51.9961)/(74/55.845), Ni=(8/58.6934)/(74/55.845))
print(ratios)
for x,ratio in ratios.items():
    d[x+'_r'] = (d[x]-d.Fe-np.log10(ratio)).where(d[x+'_use'])
    d[x+'_high'] = d[x+'_plus']-d.Fe_minus-np.log10(ratio)
    d[x+'_rel'] = (d.Fe_t/d[x+'_t']).where((d.Fe_t>0)&(d[x+'_t']>0))
    d[x+'_ss'] = np.log10(d[x+'_rel'])
    d[x+'_pkt'] = (d[x+'_rel']-1).clip(lower=0)/np.log(10)
    d[x+'_fresh'] = 0.
for model in ('fresh','ss','pkt'):
    for test in ('r','high','stress'):
        u=model+'_'+test
        suffix = 'high' if test=='stress' else test
        rv=pd.DataFrame({x:d[x+'_'+suffix]+d[x+'_'+model] for x in ratios})
        d[u]=(10**(rv.min(axis=1))*(2 if test=='stress' else 1)).clip(upper=1)
        print(u,'coverage',d[u].count(),'excluded',(d[u]<.5).sum(),'of these Cr detections',((d[u]<.5)&d.Cr_det).sum(),'median',d[u].median())
print('Fe Cr Ni within 2x',len(d[d.Cr_det & d.Ni_det & (d.Cr_r.abs()<=np.log10(2)) & (d.Ni_r.abs()<=np.log10(2))]))
d['carrier']=10**(d.O_plus-d.Cr_minus)+10**(d.S_plus-d.Cr_minus)
print('carrier available',d.carrier.count(),'passing',(d.carrier<2).sum())
d.to_csv('audit_results.csv',index=False)
print(d[['star','paper','Fe','Cr','Ni','O','S','fresh_r','fresh_high','ss_high','pkt_high','carrier']].sort_values('fresh_r',ascending=False).head(12).to_string(index=False))
print('Frequency of selected studies');print(d.paper.value_counts().to_string())
