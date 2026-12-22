"""Independent radial quadrature, closure identities and robustness checks."""
import numpy as np
from scipy.special import j0
from scipy.integrate import quad
from model import UV, TRI, WAVE, BAND, Y, FLOOR, ERR, RAD, CUT, delta, predict, save, wrap
from scan import safe, STAR

# Direct area integration using mu=sqrt(1-r^2), including shadow.
# Independent adaptive wavelength integration for the off-axis emitter.
def direct(theta,f):
    mu0=(1-f)**(1/2.1404)
    v=np.empty((6,6),complex)
    for i,uv in enumerate(UV):
        a=2*np.pi*RAD*np.linalg.norm(uv)
        b=2*np.pi*RAD*1.5*(uv[0]*np.sin(theta)+uv[1]*np.cos(theta))
        for j,(center,width) in enumerate(zip(WAVE,BAND)):
            def source(t):
                w=center+t*width
                disk=quad(lambda u:2.1404*u**1.1404*j0(a*np.sqrt(1-u*u)/w),
                          0,mu0,epsabs=1e-12,epsrel=1e-12)[0]
                return disk+f*np.exp(-1j*b/w)
            v[i,j]=quad(source,-.5,.5,complex_func=True,epsabs=1e-11)[0]
    # Reconstruct phases by addition rather than complex triple product.
    p=np.angle(v,deg=True)
    return np.vstack([abs(v)**2,wrap(p[TRI[:,0]]+p[TRI[:,1]]-p[TRI[:,2]])])


if __name__=='__main__':
    checks=[]
    for theta in [0.,22.8,121.,328.5]:
        rad=np.deg2rad(theta)
        v=predict([rad])[0][0]
        d=abs(delta(direct(rad,.01),v))
        closure=abs(wrap(v[6]-v[7]+v[8]-v[9])).max()
        assert closure<1e-9 and d[:6].max()<1e-10 and d[6:].max()<1e-6
        checks.append([theta,d[:6].max(),d[6:].max(),closure])
    save('validation','angle_deg max_V2_error max_CP_deg_error closure_error_deg',checks)
    angles=np.arange(3600)*np.pi/1800
    cases=[]
    def stress(label,mask=safe,**kwargs):
        star=predict([0],0,**kwargs)[0][0]
        pred,bound=predict(angles,halfstep=np.pi/3600,**kwargs)
        res=abs(delta(pred,Y))
        err=np.hypot(ERR,2*FLOOR)
        scores=(res/err)[:,mask].max(axis=1)
        lower=(np.maximum(0,res-bound)/err)[:,mask].max(axis=1)
        cases.append([label,mask.sum(),(abs(delta(star,Y))/err)[mask].max(),scores.min(),
                      (scores<=CUT).sum(),lower.min(),(lower>CUT).sum()])
    for scale in (1.,1.00069,1.00481,1.00893):
        for alpha in (.1304,.1504):
            stress(f'scale{scale}_alpha{alpha}',scale=scale,alpha=alpha)
    for tri in range(4):
        mask=safe.copy()
        mask[6+tri]=False
        stress('drop_triangle_'+str(tri+1),mask)
    stress('center_point',radius=0)
    save('stress','case observations star_max best_max passing_centers lower_bound excluded_cells',cases)
