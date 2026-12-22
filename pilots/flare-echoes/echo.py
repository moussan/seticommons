"""AU Mic echo search, with no later sectors or archived flux tables."""
import csv
import hashlib
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from astropy.io import fits

URL=('https://archive.stsci.edu/missions/tess/tid/s0001/0000/0004/4142/0236/'
     'tess2018206045859-s0001-0000000441420236-0120-s_lc.fits')
SHA='fe601f0f82b7d89c4d303e3c3acaa43efb61e38976b47482efce577e0029c9c3'
LAGS=np.arange(15,46)
W=np.arange(-2,5)

def load():
    f=Path('au.fits')
    if not f.exists():
        with urlopen(URL,timeout=30) as remote:
            b=remote.read(3000000)
        assert hashlib.sha256(b).hexdigest()==SHA
        with f.open('xb') as out:
            out.write(b)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA
    with fits.open(f) as a:
        assert a[0].header['TICID']==441420236 and a[0].header['SECTOR']==1
        t,c,q,p,s=[a[1].data[k].astype(float) for k in
                   ('TIME','CADENCENO','QUALITY','PDCSAP_FLUX','SAP_FLUX')]
    assert np.all(np.diff(c)==1)
    good=(q==0)&np.isfinite(t+p+s)
    return t,c.astype(int),good,p,s

def save(stem,rows):
    with open(stem+'.csv','w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.10g') if isinstance(v,(float,np.floating)) else v
                        for k,v in r.items()})

def mad(v):
    return 1.4826*np.median(abs(v-np.median(v)))

def select(data,cut=8):
    t,c,good,p,s=data
    jump=.5*(p+np.roll(p,-1)-np.roll(p,1)-np.roll(p,2))
    valid=np.convolve(good.astype(int),np.ones(101),mode='same')==101
    scale=mad(jump[valid])
    selected=[]
    for i in np.flatnonzero(valid & (jump>cut*scale)):
        if selected and i-selected[-1]<=100:continue
        if np.median(p[i+2:i+5])-np.mean(p[i-2:i])<5*scale:continue
        selected.append(i)
    return np.array(selected),jump/scale,valid

def center(v):
    x=np.arange(v.shape[-1],dtype=float)
    x-=x.mean()
    return v-v.mean(axis=-1,keepdims=True)-np.sum(v*x,axis=-1,keepdims=True)*x/(x@x)

def scores(flux,events,good,lags=LAGS,w=W):
    # White-noise proxy from the MAD of adjacent differences.
    sd=mad(np.diff(flux)[good[:-1]&good[1:]])/np.sqrt(2)
    pulse=center(flux[events[:,None]+w])/sd
    norms=np.linalg.norm(pulse,axis=1)
    shapes=pulse/norms[:,None]
    offsets=events[:,None,None]+lags[None,:,None]+w[None,None,:]
    seg=center(flux[offsets])/sd
    return np.einsum('ij,ikj->ik',shapes,seg),norms,shapes,seg

if __name__=='__main__':
    data=load()
    t,c,good,p,s=data
    print('n, good',len(p),good.sum())
    for cut in (8,6,10):
        e,j,v=select(data,cut)
        print('cut,valid,n',cut,v.sum(),len(e))
        print(list(zip(c[e].tolist(),j[e].round(1).tolist()))[:24])
        if len(e):
            y,n,sh,seg=scores(p,e,good)
            print('best lag,score',2*LAGS[np.argmax(np.median(y,axis=0))],np.median(y,axis=0).max())
