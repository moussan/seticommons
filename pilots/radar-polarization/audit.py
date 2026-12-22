"""Check the unscaled linear contrast and measure conservative decision sensitivity."""
import csv
import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm
from core import image,sample,system,save,solve

def contrasts(n):
    return np.array([((np.arange(n)>=i)&(np.arange(n)<i+3)).astype(float)-.45
                     for i in range(n-2)])

def check(a,j):
    A,v,scale=sample(a,j)
    q=np.linalg.lstsq(A,v,rcond=None)[0]
    residual=np.max(np.abs(A@q-v))*scale
    assert residual<5 and min(q)>0 and np.linalg.matrix_rank(A)==len(q)
    B,b,n=system(a,j)
    H=contrasts(n)
    caps=solve((B,b,n),3)
    margins=[]
    for h,r in zip(H,caps):
        # Use measured powers directly, without the variable transformation.
        def direct(z):
            f=linprog(-np.r_[h+.45-z,np.zeros(n+2)],A_ub=B,b_ub=b,
                    bounds=[(0,None)]*n+[(None,None)]*(n+2),method='highs')
            assert f.success
            return -f.fun
        assert abs(direct(r))<1e-5
        margins.append(direct(.45))
    assert (max(margins)<0)==(max(caps)<.45)
    x=q[1:-1]
    # Conditional power certificate. Allow all compatible pixel deviations.
    support=[]
    for h in H:
        f=linprog(-np.r_[0,h,0],A_ub=np.vstack([A,-A]),
                  b_ub=np.ones(2*len(v))/scale,bounds=(None,None))
        assert f.success
        support.append(-f.fun)
    return dict(track=j+1,columns=len(v),knots=len(q),residual_px=residual,
        fitted_core_sum=x.sum(),fitted_peak_share=max(H@x)/x.sum()+.45,
        worst_margin=max(margins),max_share=max(caps)),x,H,np.array(support)

def stress(j,x,H,support,rng):
    n=len(x)
    idx=np.arange(n)
    smooth=np.polyval(np.polyfit(idx,x,2),idx)
    assert smooth.min()>0
    smooth*=x.sum()/smooth.sum()
    rows=[]
    # The coverage check requires no assumption about the surface profile.
    for shape in ['smooth','rough','glint','device','boundary','spread']:
        N=50000
        loc=rng.integers(1,n-1,N)
        bg=np.broadcast_to(smooth,(N,n)).copy()
        if shape=='rough':
            bg*=rng.exponential(size=(N,n))
            bg*=x.sum()/bg.sum(axis=1)[:,None]
        burst=np.maximum(0,1-abs(idx[None,:]-loc[:,None])/2)
        if shape=='boundary':
            # Exactly 45% in the three central channels, remaining 55% elsewhere.
            bg[burst>0]=0
            bg*=x.sum()/bg.sum(axis=1)[:,None]
        if shape=='spread':
            burst=np.exp(-.5*((idx[None,:]-loc[:,None])/2.5)**2)
        weight={'glint':.5,'device':.5,'boundary':.45,'spread':.5}.get(shape,0)
        truth=(1-weight)*bg+weight*x.sum()*burst/burst.sum(axis=1)[:,None]
        truth_edges=np.max(truth@H.T,axis=1)
        noise=rng.standard_normal(size=truth.shape)
        raw=(truth+noise)@H.T
        for tol in [0,5]:
            # If the synthetic trace differs from its interpolation by tol pixels,
            # any compatible trace differs by at most tol+5 at sampled columns.
            guard=4*np.sum(abs(H),axis=1)+(5+tol)*support
            certified=np.max(raw+guard,axis=1)<-1e-8
            assert not np.any(certified & (truth_edges>=-1e-8) & (np.max(abs(noise),axis=1)<=4))
            rows.append(dict(track=j+1,shape=shape,extra_px=tol,trials=N,
                true_concentrated=int(np.sum(truth_edges>=-1e-8)),
                naive_concentrated=int(np.sum(raw.max(axis=1)>=0)),
                certified_exclusions=int(certified.sum()),rate=certified.mean(),
                mc_se=np.sqrt(certified.mean()*(1-certified.mean())/N),
                erroneous_certificates=int(np.sum(certified & (truth_edges>=-1e-8)))))
        # Glint and device have the same mathematical profile family.
    return rows

def leakage():
    # Ideal rectangular 60 s integration. Incoherently average a drifting tone.
    offsets=np.linspace(-.5,.5,1001)
    rows=[]
    for drift in [0,.5,1,2,3,4,5]:
        steps=(np.arange(200)+.5)/200-.5
        freq=offsets[:,None]+steps[None,:]*drift
        for w in [3,5]:
            frac=sum(np.sinc(freq-k)**2 for k in range(-w//2+1,w//2+1)).mean(axis=1)
            rows.append(dict(drift_bins=drift,width=w,center=frac[500],half=frac[0],
                 min_fraction=min(frac),max_fraction=max(frac),fraction_ge90=np.mean(frac>=.9)))
    save('leakage',rows)

def main():
    a=image()
    rng=np.random.default_rng(163899)
    checks=[]
    sims=[]
    for j in range(3):
        row,x,H,bounds=check(a,j)
        checks.append(row)
        sims.extend(stress(j,x,H,bounds,rng))
    save('audit',checks)
    save('injections',sims)
    print('Gaussian union bound',2*65*norm.sf(4))
    leakage()

if __name__=='__main__':main()
