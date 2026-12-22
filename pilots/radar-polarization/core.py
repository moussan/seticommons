"""Read only Horiuchi et al. Figure 1 and bound power in short Doppler windows."""
import csv,hashlib,io
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pymupdf
from PIL import Image
from scipy.optimize import linprog

URL='https://arxiv.org/pdf/2012.02519v1'
SHA='579c4af4aa8b217be1a8d41960c2615e90bf8ac9d225d94d198b4bfd9e6069be'
# x tick sample row, y ticks from zero upwards, step, half-width, cut above baseline
PANELS=[(461,[432,365,297.5,230,162,95],50,15,91),
        (1091,[1055.5,986,917,847,778,709],20,8,114),
        (1721,[1687,1604,1520,1437,1353],20,8,93)]

def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.9g') if isinstance(v,(float,np.floating)) else v
                        for k,v in r.items()})

def image():
    path=Path('sd.pdf')
    if not path.exists():
        with urlopen(URL,timeout=45) as f:data=f.read(3000000)
        if hashlib.sha256(data).hexdigest()!=SHA:raise ValueError('Check source version')
        with path.open('xb') as f:f.write(data)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:raise ValueError('Source mismatch')
    with pymupdf.open(path) as doc:
        page=doc[11]
        assert 'Figure 1:' in page.get_text()
        im=doc.extract_image(page.get_images()[0][0])
    a=np.array(Image.open(io.BytesIO(im['image'])).convert('L'))
    assert a.shape==(1812,1256)
    return a

def sample(a,j,shift=0,shade=130,extra=0):
    row,yt,step,n,cut=PANELS[j]
    ticks=np.where(a[row]<130)[0]
    centers=[v.mean() for v in np.split(ticks,np.where(np.diff(ticks)>1)[0]+1)]
    dx,x0=np.polyfit(np.arange(-4,5)*15,centers,1)
    assert max(abs(np.array(centers)-x0-dx*np.arange(-4,5)*15))<1.6
    dy,y0=np.polyfit(np.arange(len(yt))*step,yt,1)
    assert max(abs(np.array(yt)-y0-dy*np.arange(len(yt))*step))<1
    assert extra==0 or (extra==3 and j==2)
    ix=np.arange(round(x0-(n+1+extra)*dx),round(x0+(n+1)*dx)+1)
    if j==2:ix=ix[ix<=729]  # avoid the descending OC wing
    low=round(y0)-cut
    assert not np.any(a[low-4:low+4,ix]<shade)
    points=[]
    for x in ix:
        ink=np.where(a[low:round(y0),x]<shade)[0]+low
        if len(ink):
            assert max(ink)-min(ink)<15
            points.append(((x-x0-shift)/dx,(np.median(ink)-y0)/dy))
    u,v=np.array(points).T
    # Include one nuisance knot on each side, discard points beyond them.
    use=(u>=-n-1-extra)&(u<=n+1)
    knots=np.arange(-n-1-extra,n+2)
    A=np.maximum(1-abs(u[use,None]-knots),0)
    assert np.allclose(A.sum(axis=1),1)
    return A,v[use],-dy

def system(a,j,px=5,noise=4,gain=0,shift=0,shade=130,extra=0):
    A,v,scale=sample(a,j,shift,shade,extra)
    # Unknowns are true core powers, then the measured knots including two guards.
    n=A.shape[1]-2
    I=np.eye(n)
    K=np.eye(n+2)[1:-1]
    B=np.block([[np.zeros((len(v),n)),A],[np.zeros((len(v),n)),-A],
                [-(1+gain)*I,K],[(1-gain)*I,-K]])
    b=np.r_[v+px/scale,-v+px/scale,np.full(2*n,noise)]
    return B,b,n

def solve(sys,w):
    B,b,n=sys
    # Charnes-Cooper. Scale every variable by inverse core sum.
    C=np.column_stack([B,-b])
    eq=np.r_[np.ones(n),np.zeros(n+3)]
    vals=[]
    for k in range(n-w+1):
        obj=np.zeros_like(eq)
        obj[k:k+w]=-1
        fit=linprog(obj,A_ub=C,b_ub=np.zeros(len(b)),A_eq=eq[None,:],b_eq=[1],
                    bounds=[(0,None)]*n+[(None,None)]*(n+2)+[(0,None)],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not fit.success:raise ValueError(fit.message)
        assert fit.x[-1]>0 and np.max(B@(fit.x[:-1]/fit.x[-1])-b)<1e-5,(k,fit.x[-1],max(C@fit.x))
        vals.append(-fit.fun)
    return np.array(vals)

def run():
    a=image()
    trials={'base':{},'tight':dict(px=4),'wide':dict(px=7),'noise6':dict(noise=6),
        'gain10':dict(gain=.1),'gain20':dict(gain=.2),'left':dict(shift=-1),
        'right':dict(shift=1),'light':dict(shade=190),'dark':dict(shade=75),
        'combined':dict(px=7,noise=6,gain=.2)}
    rows=[]
    scans=[]
    for label,opts in trials.items():
        for j in range(3):
            sys=system(a,j,**opts)
            for w in ([1,3,5,7,9] if label=='base' else [3]):
                f=solve(sys,w)
                offset=len(f)//2
                rows.append(dict(case=label,track=j+1,width=w,windows=len(f),
                    max_share=max(f),device_limit=min(1,max(f)/.9),
                    max_at_bin=np.argmax(f)-offset,central_share=f[offset],
                    excludes_half=int(max(f)<.45)))
                if label=='base':
                    scans.extend(dict(track=j+1,width=w,center_bin=i-offset,
                        center_Hz=(i-offset)/60,max_share=y) for i,y in enumerate(f))
            print(label,j+1,round(rows[-1]['max_share'],5),flush=True)
    save('limits',rows)
    save('windows',scans)

if __name__=='__main__':run()
