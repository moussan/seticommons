"""Geometric veto for direct rays through a continuous thin annulus."""
import numpy as np
from scipy.optimize import minimize_scalar
from rays import EPOCHS,DATES,L,S,track,predicted,locate,save

RADII=(1,2,3,5)
PLX=L[4]
N=131072

def threshold(points,R,margin,n=N):
    """Return sorted critical cosines by angle. 1 also codes no finite coverage."""
    r=np.linalg.norm(points,axis=1)
    assert np.all(r-margin>.1)
    a=(np.arange(n)+.5)*np.pi/n
    x,y=points[r+margin<=R].T
    if len(x)==0:return np.ones((2,n))
    major=np.outer(x,np.cos(a))+np.outer(y,np.sin(a))
    cross=np.outer(y,np.cos(a))-np.outer(x,np.sin(a))
    h=R**2-major**2
    cut=(R*margin+np.sqrt((major*margin)**2+h*cross**2))/h
    return np.sort(np.vstack([cut,np.ones((2,n))]),axis=0)

def summarize(points,R,mas=0,n=N):
    margin=mas/PLX
    c=threshold(points,R,margin,n)
    counts=np.count_nonzero(np.linalg.norm(points,axis=1)+margin<=R)
    return dict(R_au=R,guard_mas=mas,face_on_hits=counts,
                excluded=np.mean(1-c[0]),excluded_after_any_one_loss=np.mean(1-c[1]),
                first_gap_deg=np.rad2deg(np.arccos(np.clip(c[0].max(),0,1))),
                first_gap_one_loss_deg=np.rad2deg(np.arccos(np.clip(c[1].max(),0,1))),
                at_60deg=np.mean(c[0]<=.5),at_75deg=np.mean(c[0]<=np.cos(np.deg2rad(75))))

def recover():
    t,b,n,spread,rep=locate(detail=True)
    assert max(spread)<10
    assert list(n)==[5,5,5,13,13,13,13,14]
    model=predicted(t)
    err=np.linalg.norm(model-b,axis=1)
    dates=np.array(DATES,dtype='datetime64[m]')+np.timedelta64(12,'h')
    noon=2000+(dates-np.datetime64('2000-01-01T12:00'))/np.timedelta64(1,'m')/1440/365.25
    delta=(t-noon)*365.25
    assert max(abs(delta))<2.1 and max(err)<2.
    a=b/PLX
    save('sightlines',[dict(epoch=e,marks=n[j],max_offset_mas=spread[j],year=t[j],table_date=DATES[j],
        days_from_table_noon=delta[j],west_au=a[j,0],north_au=a[j,1],
        distance_au=np.linalg.norm(a[j]),model_au=np.linalg.norm(model[j])/PLX,
        model_residual_mas=err[j],table_noon_model_au=np.linalg.norm(predicted(noon)[j])/PLX)
        for j,e in enumerate(EPOCHS)])
    def separation(year):
        u=np.asarray(year)
        return np.linalg.norm(track(u,S)-track(u,L))
    result=minimize_scalar(lambda dt:separation(2019+dt),bounds=(.80,.92),method='bounded',
                           options={'xatol':1e-11})
    print('Gaia prior minimum (year,mas)',2019+result.x,result.fun)
    assert abs(result.fun-396.65)<.5 and abs(result.x-.86422)<.0002
    return a,t,noon,rep/PLX

def main():
    a,t,noon,rep=recover()
    out=[]
    for R in RADII:
        for mas in [0,10]:
            row=summarize(a,R,mas)
            coarser=summarize(a,R,mas,N//2)
            assert abs(row['excluded']-coarser['excluded'])<1e-7
            assert abs(row['first_gap_deg']-coarser['first_gap_deg'])<.003
            out.append(row)
    save('limits',out)
    variants={'plotted':a,'nearest_mark':rep,'no_7':a[np.array(EPOCHS)!=7],
              'no_5':a[np.array(EPOCHS)!=5],'no_5_or_7':a[~np.isin(EPOCHS,[5,7])],
              'point_lens':predicted(t)/PLX,'no_bending':predicted(t,0)/PLX,
              'theta_29.2':predicted(t,29.2)/PLX,'theta_34.2':predicted(t,34.2)/PLX,
              'point_table_noon':predicted(noon)/PLX}
    save('checks',[dict(test=name,nearest_au=min(np.linalg.norm(b,axis=1)),**summarize(b,R))
                   for name,b in variants.items() for R in RADII[1:]])
    c=threshold(a,3,0)
    g=threshold(a,3,10/PLX)
    rows=[]
    for deg in range(91):
        mu=np.cos(np.deg2rad(deg))
        rows.append(dict(inclination_deg=deg,excluded=np.mean(c[0]<=mu),
                         guarded=np.mean(g[0]<=mu),two_hits=np.mean(c[1]<=mu)))
    save('tilt',rows)

if __name__=='__main__':main()
