"""Independent forward calculation of the solar steering envelope."""
import re
from subprocess import check_output
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
from data import read,article,save
from recoil import box_minimum,UNIT,P,disk

def poppler():
    s=check_output(['pdftotext','-f','20','-l','20','-layout',str(article()),'-']).decode()
    labels=[]
    vals=[]
    radii=[]
    for row in s.splitlines():
        pairs=re.findall(r'(-?\d+\.\d+)\s*±\s*(\d+\.\d+)',row)
        if len(pairs)==3:
            labels.append(' '.join(row.split()[:2]))
            radii.append(float(row.split()[7].split('-')[0]))
            vals.append(pairs)
    names,r,y,s,hy,hs=read()
    v=np.array(vals,float)
    assert labels==names and np.array_equal(r,radii)
    assert np.array_equal(v[:,:,0],y) and np.array_equal(v[:,:,1],s)
    np.testing.assert_allclose(np.stack([hy,hs],axis=2),np.array(
          [[[5*10.**(-len(x.split('.')[-1])-1) for x in p] for p in row] for row in vals]),rtol=1.e-14,atol=0.)

def allowed(b,u,flat):
    """Allowed radial interval at fixed sideways demand u and budget b."""
    if u==0:return 0.,2*b
    if b<=0:return None
    if not flat:
        if b<u:return None
        span=np.sqrt((b-u)*(b+u))
        return u**2/(b+span),b+span
    # For a mirror at tilt theta with cosine t, radial and side
    # are 2 b t^3 and 2 b t^2 sin(theta). Solve for both tilts.
    tpeak=np.sqrt(2./3)
    def f(t):
        return 2*b*t**2*np.sqrt(max(0.,1.-t*t))-u
    if f(tpeak)<0:return None
    if f(tpeak)==0:return 2*b*tpeak**3,2*b*tpeak**3
    a=brentq(f,0.,tpeak,xtol=1.e-15)
    c=brentq(f,tpeak,1.,xtol=1.e-15)
    return 2*b*a**3,2*b*c**3

def run():
    poppler()
    names,r,y,s,hy,hs=read()
    z=norm.isf(.05/(2*y.size))
    w=hy+z*(s+hs)
    results=[]
    for flat in [False,True]:
        area,vector=box_minimum(y,w,flat)
        for i,name in enumerate(names):
            low=y[i]-w[i]
            high=y[i]+w[i]
            def closest(a,b):
                if a*b<=0:return 0.
                return min(abs(a),abs(b))
            u=np.hypot(closest(low[1],high[1]),closest(low[2],high[2]))
            def interval(budget):
                limits=allowed(budget,u,flat)
                if limits is None:return None
                a,b=limits
                l,h=max(a,low[0]),min(b,high[0])
                if l>h:return None
                return l,h
            start,end=0.,100.
            assert interval(end)
            for _ in range(64):
                mid=(start+end)/2
                if interval(mid):
                    end=mid
                else:
                    start=mid
            if interval(0.) is not None:end=0.
            assert abs(end-area[i]*P/UNIT)<1.e-10
            b=disk(r[i])*P/UNIT
            own=interval(b)
            assert (own is None)==(area[i]>disk(r[i]))
            assert interval(10*b)
            v=vector[i]
            if area[i]>0:
                direction=v/np.linalg.norm(v)
                recon=2*(area[i]*P/UNIT)*direction[0]**(2 if flat else 1)*direction
                assert np.linalg.norm(v-recon)<1.e-11
            row=dict(object=name,geometry='flat' if flat else 'redirect',
                     min_side=u,forward_disks=end/b,one_disk_ok=int(own is not None),
                     radial_low=own[0] if own else '',radial_high=own[1] if own else '')
            if not flat:
                # Distance from the permitted acceleration box to the
                # photon momentum ball, allowing any extra acceleration.
                dist=np.hypot(closest(low[0]-b,high[0]-b),u)
                missing=max(dist-b,0.)
                mass=4*np.pi*r[i]**3*1000/3
                row.update(extra_min_m_s2=missing*UNIT,
                           optimal_jet_min_kg_s=missing*UNIT*mass/500)
            else:
                row.update(extra_min_m_s2='',optimal_jet_min_kg_s='')
            results.append(row)
    save('forward',results)
    print('Both PDF readers and all 14 model bounds agree')

if __name__=='__main__':
    run()
