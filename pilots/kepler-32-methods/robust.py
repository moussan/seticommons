"""An exploratory test against a union of harmonic subspaces, separate from the frozen design."""
from itertools import combinations
import numpy as np
from scipy.stats import norm
from scipy.linalg import solve_triangular, block_diag
from catalogue import sample, dump
from detector import Detector, J
ALPHA=.01
Z=norm.isf(ALPHA/(36*32))
SUB=np.array(list(combinations(range(15),5)))
COL=(2*SUB[:,:,None]+np.arange(2)).reshape(-1,10)
def contrast(d,t,model):
    # Null mean in local nuisance terms plus up to five arbitrary global harmonics.
    n=d.n
    blocks=[np.column_stack([np.ones(len(n[a])),n[a]%32,(-1.)**n[a]]) for a,*_ in d.parts]
    X=block_diag(*blocks)
    angle=2*np.pi*(n[:,None]%32)*np.arange(1,16)/32
    F=np.stack([np.cos(angle),np.sin(angle)],axis=2).reshape(len(n),30)
    M=np.c_[X,F,d.c,t[:,1]]/t[:,2,None]
    if model=='correlated':
        bins=np.floor(t[:,3]/93)
        cov=.5*np.eye(len(n))+.375*np.exp(-abs(n[:,None]-n)/4)+.125*(bins[:,None]==bins)
        M=solve_triangular(np.linalg.cholesky(cov),M,lower=True)
    p=X.shape[1]
    B=np.linalg.qr(M[:,:p],mode='reduced')[0]
    D=M[:,p:]-B@(B.T@M[:,p:])
    G=D.T@D
    L=np.linalg.cholesky(G[COL[:,:,None],COL[:,None,:]])
    # Whiten the Gram projection on every candidate subset. Last 33 RHS are codes and y.
    proj=np.linalg.solve(L,G[COL,30:])
    info=np.diag(G)[30:62]-(proj[:,:,:32]**2).sum(1)
    xy=G[30:62,-1]-np.einsum('bij,bi->bj',proj[:,:,:32],proj[:,:,-1])
    assert np.all(info>0)
    sig=np.sqrt(info)
    z=xy/sig
    # Cross-check every phase against explicit fits for three spaced-out subsets.
    for b in (0,1501,3002):
        sub=D[:,COL[b]]
        R=D[:,30:62]-sub@np.linalg.lstsq(sub,D[:,30:62],rcond=None)[0]
        assert np.allclose(R.T@D[:,-1]/np.linalg.norm(R,axis=0),z[b],atol=1e-8)
    return z,sig

def main():
    data,_=sample()
    rs=[];tot=[];emp=[]
    for model in ('diagonal','correlated'):
        for k,t in data.items():
            d=Detector(t)
            z,sig=contrast(d,t,model)
            # Realized-noise amplitude necessary to pass at the true input phase.
            need=((Z-z)/sig).max(0)
            emp.append(dict(koi=k,model=model,best_min_z=z.min(0).max(),
                         phases_above=int((need<0).sum()),worst_noise_z=z.max(),
                         min_A=need.min(),median_A=np.median(need),max_A=need.max()))
            # Sufficient no-pass certificate for ALL possible injections lying in a
            # given nuisance span, since that same projection annihilates the injection.
            for label,tones in [('pair',(11,13)),('three',(5,11,13)),('five',(5,7,9,11,13))]:
                covers=np.all([np.any(SUB+1==f,axis=1) for f in tones],axis=0)
                best=z[covers].min(0).max()
                emp[-1][label+'_max_z']=best
            for A in (.005,.01,.02,.05,.10):
                Y=t[:,1:2]+A*d.c
                peak,ph,s1,s2,s3,s4=d.evaluate(Y)
                exact=(ph==J)&(s3>.5597034133789378)
                rs.append(dict(koi=k,model=model,A=A,trials=32,existing_exact=exact.sum(),
                               robust_true_phase=(need<A).sum(),combined_exact=sum(exact&(need<A)),
                               combined_1p5=sum(exact&((z+A*sig).min(0)>1.5*Z))))
        for A in (.005,.01,.02,.05,.10):
            items=[r for r in rs if r['model']==model and r['A']==A]
            tot.append(dict(model=model,A=A,critical_Z=Z,**{m:sum(r[m] for r in items)
                      for m in ['trials','existing_exact','robust_true_phase','combined_exact','combined_1p5']}))
    dump('robust_hosts',emp)
    dump('robust_recovery',rs)
    dump('robust_totals',tot)
    for m in ('diagonal','correlated'):
        print(m, {col:max(r[col] for r in emp if r['model']==m)
              for col in ['best_min_z','pair_max_z','three_max_z','five_max_z']})
if __name__=='__main__':
    main()
