"""Locate eight measured HST major-image positions relative to LAWD 37."""
from pathlib import Path
import csv,hashlib
from urllib.request import urlopen
import numpy as np
import pymupdf
import erfa

URL='https://arxiv.org/pdf/2206.01814v2'
SHA='f7fad28d18fc181095b36c8d654c291567b9301a5361d0914d37892bacf0e425'
# McGill et al. equations 2 and 4. West and north, mas and Julian years.
S=np.array([35186.9625,45709.7257,8.89044,.03676,.19940])
L=np.array([45825.73799,46592.48286,-2661.63959,-344.93250,215.67527])
EPOCHS=[1,2,3,5,6,7,8,9]
DATES=['2019-05-01','2019-09-18','2019-10-25','2019-11-26','2019-12-05',
       '2020-01-03','2020-05-05','2020-09-16']

def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.10g') if isinstance(v,(float,np.floating)) else v
                        for k,v in r.items()})

def article():
    path=Path('lawd.pdf')
    if not path.exists():
        with urlopen(URL,timeout=45) as response:
            data=response.read(8000000)
        if hashlib.sha256(data).hexdigest()!=SHA:raise ValueError('Check article version')
        with path.open('xb') as f:f.write(data)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:raise ValueError('Bad input')
    return path

def track(t,params):
    alpha,delta=np.deg2rad([176.46045340,-64.84488414])
    east=[-np.sin(alpha),np.cos(alpha),0.]
    north=[-np.sin(delta)*np.cos(alpha),-np.sin(delta)*np.sin(alpha),np.cos(delta)]
    earth=erfa.epv00(2451545.,(t-2000)*365.25)[1]['p']
    factors=earth@np.array([east,-np.array(north)]).T
    return params[:2]+(t-2016.)[...,None]*params[2:4]+params[4]*factors

def predicted(t,theta=31.4):
    delta=track(t,S)-track(t,L)
    length=np.linalg.norm(delta,axis=-1)
    return delta*(.5+.5*np.sqrt(1+4*(theta/length)**2))[...,None]

def panels():
    with pymupdf.open(article()) as pdf:
        page=pdf[6]
        assert 'Figure 5.' in page.get_text()
        d=page.get_drawings()
    coordinates=[]
    colors=[d[i]['fill'] for i in range(302,318,2)]
    for first,xt,yt,unit,curve,idx in [(318,[240,245,250],[271,278,282],10,292,0),
                                       (469,[409,414,419],[440,449,455],3,464,1)]:
        x=np.array([d[i]['rect'].x0 for i in xt])
        y=np.array([d[i]['rect'].y0 for i in yt])
        assert abs(x[1]-x.mean())<.001 and abs(y[1]-y.mean())<.001
        def time(u):return 2020+2*(u-x[1])/(x[2]-x[0])
        def value(v):return 2*unit*(v-y[1])/(y[2]-y[0])
        # Infer additive axis offset from the dashed Gaia prediction.
        edges=d[curve]['items']
        assert all(q[0]=='l' for q in edges)
        a,b=np.array([q[1] for q in edges]+[edges[-1][2]]).T
        offsets=track(time(a),S)[:,idx]-value(b)
        assert np.ptp(offsets)<.001
        marks=[]
        for i in range(first,first+81):
            m=d[i]
            assert m['type']=='fs' and m['color']==(0.,0.,0.)
            r=m['rect']
            u,v=(r.x0+r.x1)/2,(r.y0+r.y1)/2
            if len(m['items'])==5: # pentagon is asymmetric in y
                u,v=np.mean([list(q[1]) for q in m['items']],axis=0)
            marks.append([colors.index(m['fill']),time(u),value(v)+np.median(offsets)])
        coordinates.append(np.array(marks))
        print('axis',idx,'offset median and span',np.median(offsets),np.ptp(offsets))
    a,b=coordinates
    assert np.array_equal(a[:,0],b[:,0])
    assert np.max(abs(a[:,1]-b[:,1]))*365.25<.02
    return a[:,0].astype(int),(a[:,1]+b[:,1])/2,np.column_stack((a[:,2],b[:,2]))

def locate(detail=False):
    k,t,xy=panels()
    epoch=np.array([np.median(t[k==i]) for i in range(8)])
    ray=np.array([np.median(xy[k==i]-track(t[k==i],L),axis=0) for i in range(8)])
    if detail:
        centered=xy-track(t,L)
        norm=np.linalg.norm(centered-ray[k],axis=1)
        spread=[np.max(norm[k==i]) for i in range(8)]
        representatives=[centered[k==i][np.argmin(norm[k==i])] for i in range(8)]
        return epoch,ray,np.bincount(k),np.array(spread),np.array(representatives)
    return epoch,ray,np.bincount(k)

if __name__=='__main__':
    t,b,n=locate()
    for i,label in enumerate(EPOCHS):
        print(label,n[i],2000+(t[i]-2000),str(np.datetime64('2000-01-01T12:00')+
              np.timedelta64(int((t[i]-2000)*365.25*1440),'m')),b[i].round(3),
              (b[i]-predicted(t)[i]).round(3),round(np.linalg.norm(b[i])/L[4],5))
    t=np.linspace(2019.7,2020.,5001)
    a=np.linalg.norm(track(t,S)-track(t,L),axis=1)
    print('closest',t[a.argmin()],a.min())
