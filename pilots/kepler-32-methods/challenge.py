"""Stress both simulated cuts and the historic cut. No re-optimization."""
import csv

import numpy as np
from catalogue import OUT,dump,sample
from detector import Detector,WORD,J
def main():
    with (OUT/'simulation.csv').open() as f:
        c=[float(r['threshold']) for r in csv.DictReader(f)]
    cuts=[.5597034133789378,*c]
    rows=[];obs=[]
    data,_=sample()
    for k,D in data.items():
        d=Detector(D)
        n=d.n[:,None]%32
        y=D[:,1:2]
        signals=[('observed',y),('code',y+.05*d.c)]
        pair=np.cos(2*np.pi*(11*n+J.repeat(32))/32)+np.cos(2*np.pi*(13*n+np.tile(J,32))/32)
        signals.append(('pair',y+.05*pair))
        for name,tones in [('three',(5,11,13)),('five',(5,7,9,11,13))]:
            wave=sum(np.cos(2*np.pi*(n+J)*w/32+np.angle(np.fft.fft(WORD)[w])) for w in tones)
            signals.append((name,y+.05*np.sqrt(2/len(tones))*wave))
        for kind,Y in signals:
            r,ph,one,two,old,new=d.evaluate(Y)
            row=dict(koi=k,B=d.B,first_n=np.sum(d.n//32<=d.n[d.parts[d.h-1][0]][0]//32),
                     total=len(y),kind=kind,trials=len(ph),
                     historic=sum(old>cuts[0]),historic_plus=sum(new>cuts[0]),
                     simulated=sum(old>cuts[1]),simulated_plus=sum(new>cuts[2]))
            rows.append(row)
            if kind=='observed':
                obs.append(dict(koi=k,phase=ph[0],screen=r[0],positive=np.isfinite(one[0]),
                                pairs=np.isfinite(old[0]),min_original=old[0] if np.isfinite(old[0]) else None,
                                min_extra=new[0] if np.isfinite(new[0]) else None))
    dump('stresses',rows)
    dump('gates',obs)
    sums=[]
    for kind,_ in signals:
        a=[x for x in rows if x['kind']==kind]
        for sample_type,b in [('all',a),('odd blocks',[x for x in a if x['B']%2]),
                              ('even blocks',[x for x in a if x['B']%2==0])]:
            sums.append(dict(kind=kind,subset=sample_type,hosts=len(b),
                        **{key:sum(z[key] for z in b) for key in list(b[0])[5:]}))
    dump('totals',sums)
    paired=[a for a in sums if a['kind']=='pair' and a['subset']=='all'][0]
    assert paired['historic']==100 and paired['historic_plus']==0

if __name__=='__main__':
    main()
