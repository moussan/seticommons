"""Obtain band summaries from the upper panel of Mueller et al. Figure 3."""
import hashlib
import csv
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pymupdf

URL='https://arxiv.org/pdf/0908.4198v1'
SHA='9794c9d6e9e9059fb85ff41ba4a2e49ed3d1f22ec85d0efe9fc6b057f2332b76'
BANDS=[(10,13),(16,19),(25,31)]

def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.9g') if isinstance(v,(float,np.floating)) else v
                        for k,v in r.items()})

def read():
    p=Path('paper.pdf')
    if not p.exists():
        with urlopen(URL,timeout=45) as f:
            data=f.read(2000000)
        if hashlib.sha256(data).hexdigest()!=SHA:raise ValueError('Check source version')
        with p.open('xb') as f:f.write(data)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA:raise ValueError('Unexpected PDF')
    with pymupdf.open(p) as doc:
        assert 'Fig. 3.' in doc[19].get_text()
        d=doc[19].get_drawings()
    x0,x1=d[1]['rect'].x0,d[7]['rect'].x0
    y0,y1=d[65]['rect'].y0,d[69]['rect'].y0
    def wave(x):return 5+30*(x-x0)/(x1-x0)
    def val(y):return .6+.8*(y-y0)/(y1-y0)
    assert abs(val(d[67]['rect'].y0)-1)<.0001
    assert abs(wave(d[4]['rect'].x0)-20)<.001
    results={}
    for obs,markers,bars in [('1.2',584,824),('1.7',100,342)]:
        # Clipping below 10 microns can remove symbols. Match by x within the bands.
        m=np.array([list(q['rect']) for q in d[markers:bars]])
        e=np.array([list(q['rect']) for q in d[bars:bars+242]])
        assert np.all(e[:,0]==e[:,2]) and np.all(np.diff(e[:,0])>0)
        u=wave(e[:,0])
        results[obs]=[]
        for lo,hi in BANDS:
            k=(u>=lo)&(u<=hi)
            x=e[k,0]
            mid=(e[k,1]+e[k,3])/2
            err=(val(e[k,1])-val(e[k,3]))/2
            nearest=np.argmin(abs(x[:,None]-(m[:,0]+m[:,2])/2),axis=1)
            a=m[nearest]
            assert max(abs(x-(a[:,0]+a[:,2])/2))<.01
            assert max(abs(mid-(a[:,1]+a[:,3])/2))<.005
            assert np.all(e[k,1]>y1) and np.all(e[k,3]<y0)
            assert min(abs(u-lo))>.001 and min(abs(u-hi))>.001
            results[obs].append((u[k],val(mid),err))
        assert [len(v[0]) for v in results[obs]]==[49,33,33]
    return results

if __name__=='__main__':
    for obs,bands in read().items():
        for w,y,s in bands:print(obs,len(w),y.mean(),s.mean())
