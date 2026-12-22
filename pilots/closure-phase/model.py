"""Forward model for a central shadow with displaced light replacement."""
import hashlib
import urllib.request
from pathlib import Path
import csv
import numpy as np
from astropy.io import fits
from scipy.special import gamma, j0, jv
from scipy.stats import norm
from numpy.polynomial.legendre import leggauss

URL = ('https://raw.githubusercontent.com/fabienbaron/OITOOLS.jl/'
       'cea9c7f53b26f6c0588e468ef9057fd06995d4e8/demos/data/AlphaCenA.oifits')
DIGEST = '14b3e5ef83e99090f64f6d442f076e70cfab83c15564147273ed413b6a07db7a'
RAD = 4.251*np.pi/(180*3600000)
CUT = norm.isf(.05/(2*60))


def read():
    path = Path('AlphaCenA.oifits')
    data = path.read_bytes() if path.exists() else urllib.request.urlopen(URL, timeout=45).read()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError('Unexpected file, check provenance')
    if not path.exists():
        path.write_bytes(data)
    with fits.open(path) as h:
        assert h[0].header['OBJECT']=='Alpha_Cen_A'
        for i in [8,13]:
            assert h[i].header['INSNAME']==h[3].header['INSNAME']
            assert np.max(abs(h[i].data['MJD']-57536.09541939))<1e-7
            assert not h[i].data['FLAG'].any()
        a, b, w = (h[i].data for i in [8,13,3])
        uv = np.array([a['UCOORD'],a['VCOORD']]).T
        triangles = []
        for row in b:
            i,j,k = row['STA_INDEX']
            tri = [np.flatnonzero(np.all(a['STA_INDEX']==pair,axis=1)).item()
                   for pair in ([i,j],[j,k],[i,k])]
            ref = [[row['U1COORD'],row['V1COORD']],[row['U2COORD'],row['V2COORD']]]
            assert np.allclose(uv[tri], [*ref,np.sum(ref,axis=0)],atol=1e-9,rtol=0)
            triangles.append(tri)
        y = np.vstack([a['VIS2DATA'],b['T3PHI']])
        err = np.vstack([a['VIS2ERR'],b['T3PHIERR']])
        assert y.shape==(10,6) and np.all(err>0) and np.isfinite(y+err).all()
        return uv,np.array(triangles),w['EFF_WAVE'].astype(float),w['EFF_BAND'].astype(float),y,err


UV, TRI, WAVE, BAND, Y, ERR = read()
FLOOR = np.repeat([.00025,1.], [6,4])[:,None]


def wrap(a):
    return (a+180)%360-180


def delta(a,b):
    d = a-b
    d[...,6:,:] = wrap(d[...,6:,:])
    return d


def predict(angles, f=.01, radius=1.5, scale=1., alpha=.1404, order=9,
            kind='pair', incoherent=False, halfstep=0.):
    """Angles in radians. Optional componentwise upper error bound in a cell."""
    t,w = leggauss(order)
    w = w/2
    lam = scale*(WAVE[:,None]+BAND[:,None]*t/2)
    q = 2*np.pi*RAD*UV[:,None,None,:]/lam[None,:,:,None]
    x = np.linalg.norm(q,axis=-1)
    nu = 1+alpha/2
    star = gamma(nu+1)*(2/x)**nu*jv(nu,x)
    # Cumulative blocked flux is 1-(1-r^2)^nu. Integrate in flux coordinates.
    u,v = leggauss(16)
    r = np.sqrt(1-(1-f*(u+1)/2)**(1/nu))
    lost = f*(j0(x[...,None]*r)@(v/2))
    baseline, flux, norm0 = star-lost, f, 1.
    if kind=='companion':
        baseline, norm0 = star, 1+f
    elif kind=='shadow':
        flux, norm0 = 0., 1-f
    elif kind=='spot':
        # Phenomenological unresolved decrement on the disk.
        baseline, flux, norm0, radius = star,-f,1-f,.65
    elif kind!='pair':
        raise ValueError(kind)
    unit = np.stack([np.sin(angles),np.cos(angles)],axis=1)
    phase = radius*np.einsum('ad,bcwd->abcw',unit,q)
    z = (baseline+flux*np.exp(-1j*phase))/norm0
    bound = abs(flux)*radius*x*halfstep/norm0
    i,j,k = TRI.T
    if incoherent:
        vs = abs(z)**2@w
        cp = np.angle((z[:,i]*z[:,j]*z[:,k].conj())@w,deg=True)
        assert halfstep==0
        return np.concatenate([vs,cp],axis=1),0.
    m = z@w
    vs = abs(m)**2
    cp = np.angle(m[:,i]*m[:,j]*m[:,k].conj(),deg=True)
    b = bound@w
    dv = b*(2*abs(m)+b)
    da = np.degrees(np.arcsin(np.minimum(1,b/np.maximum(abs(m),1e-30))))
    da = np.where(b>=abs(m),180.,da)
    dc = np.minimum(180.,da[:,i]+da[:,j]+da[:,k])
    return np.concatenate([vs,cp],axis=1), np.concatenate([dv,dc],axis=1)


def save(name, header, rows):
    with open(name+'.csv','w',newline='') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([format(x,'.9g') if isinstance(x,(float,np.floating)) else x for x in row])
