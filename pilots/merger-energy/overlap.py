"""Direct disjoint-contour test under synthetic relative translation errors."""
import numpy as np
from scipy.spatial import ConvexHull
from contours import load,CENTERS
from energy import save,evolve
from check import inside
from trials import covariance

def overlap(p,q,d):
    """Test p against q + d for continuous random displacements (ties ignored)."""
    # Displacements yielding overlap lie in the convex hull of all differences.
    cloud=(p[:,None,:]-q[None,:,:]).reshape(-1,2)
    hull=cloud[ConvexHull(cloud).vertices]
    possible=inside(hull,d[:,0],d[:,1])
    hit=np.zeros(len(d),bool)
    # A contained vertex suffices. Test at least one on each shape,
    # with extra shortcut probes to minimize segment checks.
    for a,b,sign in [(p,q,1.),(q,p,-1.)]:
        for vertex in a[::10]:
            i=np.flatnonzero(possible & ~hit)
            if not len(i):return hit
            hit[i]=inside(b,*(vertex-sign*d[i]).T)
    # Remaining overlaps must involve a crossing. Solve d = p_i - q_j
    # + u dp_i - v dq_j, with u,v in [0,1]. Exact tangencies have zero
    # probability for continuous 2D translation errors.
    e=q-np.roll(q,-1,axis=0)
    for z,step in zip(p,np.roll(p,-1,axis=0)-p):
        i=np.flatnonzero(possible & ~hit)
        if not len(i):break
        b=d[i,None,:]+q-z
        det=step[0]*e[:,1]-step[1]*e[:,0]
        keep=det!=0
        u=(b[:,:,0]*e[:,1]-b[:,:,1]*e[:,0])[:,keep]/det[keep]
        v=(step[0]*b[:,:,1]-step[1]*b[:,:,0])[:,keep]/det[keep]
        hit[i]=((u>=0)&(u<=1)&(v>=0)&(v<=1)).any(axis=1)
    return hit

def run():
    seed=310914
    rng=np.random.default_rng(seed)
    rect=np.array([[-2.,-.5],[2.,-.5],[2.,.5],[-2.,.5]])
    d=rng.uniform(-4,4,(1000,2))
    assert np.all(overlap(rect,rect[:,::-1],d)==(abs(d)<2.5).all(axis=1))
    shapes=load()
    pre=shapes['prediction']
    base=np.array(CENTERS['prediction'])
    n=20000
    rows=[]
    for name in ('late','peak'):
        post=shapes[name]
        p=pre-base
        q=post-CENTERS[name]
        cov=covariance(pre)+covariance(post)
        draws=rng.standard_normal((n,2))@np.linalg.cholesky(cov).T
        for factor in [1.,1.25]:
            for x in (0.,.5,.9):
                shift=np.array(evolve(base,x,1.))-base
                d=factor*draws+shift
                hits=overlap(p,q,d)
                assert np.array_equal(hits[:1000],overlap(q,p,-d[:1000]))
                k=int((~hits).sum())
                rows.append(dict(ringdown=name,true_over_quoted=factor,depletion=x,
                    efficiency=1,seed=seed,trials=n,disjoint=k,rate=k/n))
    save('overlap',rows)

if __name__=='__main__':
    run()
