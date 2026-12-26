"""Profile out a separate noise scale for each possible stellar harmonic model."""
from scipy.stats import t as student
import numpy as np
from scipy.linalg import solve_triangular, block_diag
from catalogue import sample,dump
from detector import Detector,J,WORD
from robust import COL,SUB,ALPHA,Z
CUT=.5597034133789378

def score(d,t,model):
    n=d.n
    X=block_diag(*(np.c_[np.ones(len(n[a])),n[a]%32,(-1.)**n[a]] for a,*_ in d.parts))
    angle=(n[:,None]%32)*np.arange(1,16)*2*np.pi/32
    F=np.stack([np.cos(angle),np.sin(angle)],axis=2).reshape(len(n),30)
    y=t[:,1:2]
    wave=sum(np.cos(2*np.pi*(n[:,None]%32+J)*w/32+np.angle(np.fft.fft(WORD)[w]))
             for w in (5,7,9,11,13))
    fake=y+.05*np.sqrt(2/5)*wave
    peak,phase,*g=d.evaluate(fake)
    # Deliberate misspecification. Freeze the five-tone rule before these tests.
    six=(5,7,9,11,13,3)
    more=[]
    for delta in (0.,0.01):
        signal=sum(np.cos(2*np.pi*(n[:,None]*(w+delta)+J*w)/32+
                          np.angle(np.fft.fft(WORD)[w])) for w in six)
        more.append(y+.05*np.sqrt(2/6)*signal)
    A=np.c_[X,F,d.c,y,fake,*more]/t[:,2,None]
    if model=='correlated':
        bins=np.floor(t[:,3]/93)
        cov=.5*np.eye(len(n))+.375*np.exp(-abs(n[:,None]-n)/4)+.125*(bins[:,None]==bins)
        A=solve_triangular(np.linalg.cholesky(cov),A,lower=True)
    p=X.shape[1]
    B=np.linalg.qr(A[:,:p],mode='reduced')[0]
    R=A[:,p:]-B@(B.T@A[:,p:])
    G=R.T@R
    L=np.linalg.cholesky(G[COL[:,:,None],COL[:,None,:]])
    P=np.linalg.solve(L,G[COL,30:])
    W=P[:,:,:32]
    sig=np.sqrt(np.diag(G)[30:62]-(W**2).sum(1))
    df=len(n)-p-11
    assert df>0
    crit=student.isf(ALPHA/(36*32),df)
    def test(phase,PY,yy,cy):
        z=(cy-np.einsum('bij,bij->bj',W[:,:,phase],PY))/sig[:,phase]
        residual=yy-(PY*PY).sum(1)-z*z
        assert residual.min()>0
        se=np.sqrt(residual/df)
        # Worst-case required additional amplitude on that exact code column.
        return ((crit*se-z)/sig[:,phase]).max(0), (z/se).min(0), z.min(0)
    need,t0,_=test(J,P[:,:,32:33],G[62,62],G[30:62,62])
    _,fake_min,zfake=test(phase,P[:,:,33:65],np.diag(G)[63:95],G[30+phase,63+J])
    stress={}
    for h,(name,series) in enumerate(zip(('six','detuned_six'),more)):
        _,phs,_,_,s3,_=d.evaluate(series)
        a=65+32*h
        _,mn,_=test(phs,P[:,:,a:a+32],np.diag(G)[30+a:62+a],G[30+phs,30+a+J])
        stress[name+'_historical']=int(sum(s3>CUT))
        stress[name+'_student']=int(sum((s3>CUT)&(mn>crit)))
    # For each named nuisance, any added signal in that subspace disappears
    # under every covering projection. Inspect all phases of the unchanged noise.
    z0=(G[30:62,62]-np.einsum('bij,bi->bj',W,P[:,:,32]))/sig
    se0=np.sqrt((G[62,62]-(P[:,:,32]**2).sum(1)[:,None]-z0*z0)/df)
    q={}
    for name,tones in [('pair',(11,13)),('triple',(5,11,13)),('five',(5,7,9,11,13))]:
        covers=np.all([np.any(SUB+1==f,axis=1) for f in tones],axis=0)
        q[name+'_certificate']=float(np.max(np.min((z0/se0)[covers],axis=0))/crit)
    assert np.allclose((z0/se0).min(0),t0)
    combined=[]
    for h in (.005,.01,.02,.05,.10):
        _,ph,_,_,gate,_=d.evaluate(y+h*d.c)
        combined.append(int(((gate>CUT)&(ph==J)&(need<h)).sum()))
    # Direct least-squares check, without Gram projection, of all t statistics
    # for the 5-tone nuisance that was used in the main adversarial example.
    idx=np.flatnonzero(np.all(SUB+1==[5,7,9,11,13],axis=1))[0]
    mat=np.c_[A[:,:p],A[:,p+COL[idx]]]
    Q0=np.linalg.qr(mat,mode='reduced')[0]
    codes=A[:,p+30:p+62]
    codes=codes-Q0@(Q0.T@codes)
    y0=A[:,p+62]
    y0=y0-Q0@(Q0.T@y0)
    codes=codes/np.linalg.norm(codes,axis=0)
    f=codes.T@y0
    direct=f/np.sqrt(((y0[:,None]-codes*f)**2).sum(0)/df)
    assert np.allclose(direct,z0[idx]/se0[idx],atol=1e-8)
    return dict(df=df,critical_t=crit,noise_peak=t0.max(),
                code_005=combined[0],code_010=combined[1],code_020=combined[2],
                code_050=combined[3],code_100=combined[4],five_historic=int(sum(g[-2]>CUT)),
                five_known=int(sum((g[-2]>CUT)&(zfake>Z))),
                five_student=int(sum((g[-2]>CUT)&(fake_min>crit))),**q,**stress)

def main():
    data,_=sample()
    rows=[]
    for m in ('diagonal','correlated'):
        r=[dict(koi=k,model=m,**score(Detector(t),t,m)) for k,t in data.items()]
        print(m,{j:sum(a[j] for a in r) if j.startswith(('code_','six_','detuned_')) or j.startswith('five_') and
                 not j.endswith('certificate') else max(a[j] for a in r) for j in list(r[0])[2:]},flush=True)
        rows.extend(r)
    dump('student',rows)
if __name__=='__main__':
    main()
