"""Verify witnesses through an alternate Kerr formula and a ray-crossing grid."""
import csv
import numpy as np
from contours import CENTERS,load
from energy import save,altered

def H(m,a):
    return m*np.cos(np.arcsin(a)/2)

def move(m,a,x,e):
    t=m-H(m,a)
    n=m-e*x*t
    return n,np.sin(2*np.arccos((m-t+(1-e)*x*t)/n))

def inside(shape,m,a):
    found=np.zeros(m.shape,dtype=bool)
    for (u,v),(w,z) in zip(shape,np.roll(shape,1,axis=0)):
        if z!=v:
            found^=((v>a)!=(z>a))&(m<u+(w-u)*(a-v)/(z-v))
    return found

def distance(shape,m,a):
    s=np.array([.01,1.])
    delta=(np.roll(shape,1,axis=0)-shape)*s
    d=(np.array([m,a])-shape)*s
    u=np.clip(np.sum(d*delta,axis=1)/np.sum(delta**2,axis=1),0,1)
    return np.min(np.linalg.norm(d-u[:,None]*delta,axis=1))

def verify(shapes):
    scales=dict(nominal=(1,0),expand=(1.1,0),shrink=(.9,0),
                favor=(1,.005),oppose=(1,-.005))
    results={}
    for file,count in [('envelope',12),('bounds',50)]:
        with open(file+'.csv') as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==count
        for row in rows:
            key=row['test'],row['ringdown']
            p=altered(shapes,*scales[key[0]])
            m,a,n,b,e,lo,hi=map(float,(row[col] for col in ('M_before','spin_before',
                'M_after','spin_after','efficiency','feasible','upper')))
            x=1-(n-H(n,b))/(m-H(m,a))
            assert 0<=e<=1 and 0<x<=1 and m>=n and a>=b and H(n,b)>=H(m,a)-1.e-8
            assert np.max(np.abs(np.array(move(m,a,x,e))-[n,b]))<1.e-8
            assert distance(p['prediction'],m,a)<1.e-9 and distance(p[key[1]],n,b)<1.e-9
            assert abs(1-n/m-float(row['export_over_mass']))<1.e-9
            if file=='envelope':
                assert abs(x-float(row['depletion']))<1.e-9
                assert abs(lo-(x if row['objective']=='depletion' else 1-n/m))<1.e-9
                results[key+(row['objective'],)]=(lo,hi)
            else:
                assert abs(lo-x)<1.e-9
                assert abs((H(n,b)/H(m,a))**2-float(row['horizon_area_ratio']))<1.e-9
                if key[0] in ('nominal','expand','shrink'):
                    assert x<=results[key+('depletion',)][1]
                    assert 1-n/m<=results[key+('export',)][1]
                    if e==1:
                        assert hi>=results[key+('depletion',)][0]
                results[key+(e,)]=(lo,hi)
    return results

def example_grid(shapes,results):
    rows=[]
    boxes=[]
    for test,scale in [('nominal',1.),('expand',1.1)]:
        p=altered(shapes,scale)
        pre=p['prediction']
        m,a=np.meshgrid(np.arange(250,451)/5.,np.arange(200,451)/500.)
        use=inside(pre,m,a)
        m,a=m[use],a[use]
        for name in ['late','peak']:
            post=p[name]
            # Relax each region to the product of its projections.
            s,t=max(pre[:,1]),min(post[:,1])
            r=H(1.,s)/H(1.,t)
            low=max(min(pre[:,0]),min(post[:,0])/r)
            high=min(max(pre[:,0]),max(post[:,0])/r)
            assert low<high
            mid=(low+high)/2
            cap=1-r*(1-H(1.,t))/(1-H(1.,s))
            assert np.allclose(move(mid,s,cap,1.),[mid*r,t])
            boxes.append(dict(test=test,ringdown=name,rectangle_ceiling=cap,M_before=mid,
                              spin_before=s,M_after=mid*r,spin_after=t))
            for e in (1.,.5):
                for x in (0.,.5,.9):
                    n,b=move(m,a,x,e)
                    ok=inside(post,n,b)
                    lo,hi=results[test,name,e]
                    row=dict(test=test,ringdown=name,efficiency=e,depletion=x,
                             grid_count=len(m),matches=int(ok.sum()),upper=hi,
                             M_before='',spin_before='',M_after='',spin_after='')
                    if ok.any():
                        assert x<=hi
                        c,d=CENTERS['prediction']
                        u,v=CENTERS[name]
                        rank=((m-c)/10)**2+((a-d)/.1)**2+((n-u)/10)**2+((b-v)/.1)**2
                        k=np.argmin(np.where(ok,rank,np.inf))
                        assert min(distance(pre,m[k],a[k]),distance(post,n[k],b[k]))>1.e-9
                        row.update(M_before=m[k],spin_before=a[k],M_after=n[k],spin_after=b[k])
                    else:
                        assert x>hi, "Grid inconclusive"
                    rows.append(row)
    save('rectangles',boxes)
    save('examples',rows)

if __name__=='__main__':
    shapes=load()
    example_grid(shapes,verify(shapes))
    print('Checked 62 optimization witnesses and 24 grid tests')
