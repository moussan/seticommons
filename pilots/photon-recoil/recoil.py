"""Minimum photon collection area or flat mirror area under fitted forces."""
from statistics import NormalDist
import numpy as np
from data import read,save

UNIT=1.e-10*149597870700/86400**2
P=1361/299792458
Z=NormalDist().inv_cdf(1-.05/42)

def box_minimum(acc,width,mirror):
    # All acceleration arguments in units of 1e-10 au per day squared.
    v=np.sign(acc)*np.maximum(abs(acc)-width,0.)
    u=np.hypot(v[...,1],v[...,2])
    lower=np.maximum(0.,acc[...,0]-width[...,0])
    upper=acc[...,0]+width[...,0]
    ideal=np.sqrt(2.)*u if mirror else u
    radial=np.minimum(upper,np.maximum(lower,ideal))
    ok=(radial>0)|((radial==0)&(u==0))
    v[...,0]=radial
    radius=np.hypot(np.maximum(radial,0.),u)
    frac=radius/np.where(radial>0,radial,1.)
    minimum=np.where(ok,.5*radius*frac**(2 if mirror else 1),np.inf)
    return minimum*UNIT/P,v

def disk(r,rho=1000.):
    return .75/(rho*r)

def run():
    names,r,acc,s,ha,hs=read()
    results=[]
    stress=[]
    jets=[]
    for case,z,infl,rounding in [('baseline',Z,1.,1.),('unrounded',Z,1.,0.),
        ('formal_x1.5',Z,1.5,1.),('formal_x2',Z,2.,1.),('point',0.,1.,0.)]:
        width=rounding*ha+z*infl*(s+rounding*hs)
        for mirror in [False,True]:
            area,vec=box_minimum(acc,width,mirror)
            kind='flat' if mirror else 'redirect'
            for i,name in enumerate(names):
                ok=np.isfinite(area[i])
                ratio=area[i]/disk(r[i])
                results.append(dict(case=case,object=name,geometry=kind,
                     feasible_any_area=int(ok),min_m2_kg=area[i] if ok else '',
                     disk_multiple=ratio if ok else '',radius_m=r[i],
                     max_density_one_disk=1000./ratio if ok and ratio>0 else '',
                     radial=vec[i,0] if ok else '',transverse=vec[i,1] if ok else '',
                     normal=vec[i,2] if ok else ''))
                if case=='baseline':
                    for rho in (500,1000,2000):
                        for scale in (.5,1.,2.):
                            radius=r[i]*scale
                            multiple=area[i]/disk(radius,rho)
                            stress.append(dict(object=name,geometry=kind,density=rho,
                                    radius_m=radius,disk_multiple=multiple,
                                    fails_one=int(multiple>1.),fails_ten=int(multiple>10.)))
    # Illustrative lower mass flow at fixed 500 m/s, perfectly directed,
    # for the central perpendicular force alone at 1 au.
    for name,radius,fit in zip(names,r,acc):
        mass=4*np.pi/3*radius**3*1000
        force=mass*UNIT*np.hypot(*fit[1:])
        flow=force/500.
        jets.append(dict(object=name,force_N=force,kg_per_s=flow,
                         kinetic_over_incident=(flow*500**2/2)/(1361*np.pi*radius**2)))
    save('limits',results)
    save('sizes',stress)
    save('outflow',jets)
    print('z',Z,'unit',UNIT,'pressure',P)

if __name__=='__main__':
    run()
