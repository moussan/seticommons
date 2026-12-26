"""Independent implementation. Columns are trials. Each block has its own mask."""
import numpy as np
from itertools import combinations
J=np.arange(32)
WORD=np.array([1-2*(n.bit_count()%2) for n in range(32)])
TRIPLE=(5,11,13)
def unit(A):
    d=np.sqrt((A*A).sum(axis=0))
    return np.divide(A,d,out=np.zeros_like(A),where=d>1e-12)

def residualizer(x):
    return np.eye(len(x))-x@np.linalg.pinv(x)

class Detector:
    def __init__(self,s):
        n=s[:,0].astype(int)
        self.n=n
        self.c=WORD[(n[:,None]+J)%32]
        self.parts=[]
        cut=np.r_[0,1+np.flatnonzero(np.diff(n//32)),len(n)]
        self.h=(len(cut)-1)//2
        self.B=len(cut)-1
        w=2*np.pi*(n[:,None]%32)*np.arange(1,16)/32
        F=np.stack([np.cos(w),np.sin(w)],axis=2).reshape(len(s),30)
        Z=[]; A=[]
        for l,r in zip(cut[:-1],cut[1:]):
            t=slice(l,r)
            j=n[t]%32
            H=np.c_[np.ones(len(j)),j,(-1.)**j]
            P=residualizer(H)
            Z.append(P@self.c[t])
            A.append(P@F[t])
            extra=[]
            for modes in [(k,) for k in range(1,16)]+[TRIPLE]:
                cols=[i for k in modes for i in (2*k-2,2*k-1)]
                R=residualizer(np.c_[H,F[t][:,cols]])
                extra.append((R,unit(R@self.c[t])))
            self.parts.append((t,P,unit(Z[-1]),extra))
        self.z=unit(np.vstack(Z))
        A=np.vstack(A)
        def basis(cols):
            U,s,_=np.linalg.svd(A[:,cols],full_matrices=False)
            assert s.min()>1e-10
            return U.T
        self.one=np.vstack([basis([k,k+1]) for k in range(0,30,2)])
        self.two=np.vstack([basis([k,k+1,m,m+1]) for k,m in combinations(range(0,30,2),2)])

    def raw(self,Y):
        return np.stack([unit(P@Y[t]).T@z for t,P,z,_ in self.parts])

    def half(self,b):
        return np.minimum(b[:self.h].sum(axis=0)/np.sqrt(self.h),
                          b[self.h:].sum(axis=0)/np.sqrt(self.B-self.h))

    def evaluate(self,Y,floor=-np.inf):
        """Return unconstrained peak, phase, 1-tone pass score, 15 residual checks,
        pair test and proposed extra test. Skip scores <= floor when only tails matter."""
        profile=self.half(self.raw(Y))
        ph=profile.argmax(axis=1)
        peak=profile.max(axis=1)
        out=np.full((4,len(ph)),-np.inf)
        use=np.flatnonzero(peak>floor)
        if not len(use):
            return peak,ph,*out
        v=np.ascontiguousarray(Y[:,use])
        dot=np.einsum('ij,ij->j',self.z[:,ph[use]],v)
        def best(A,size,V):
            return ((A@V).reshape(-1,size,V.shape[1])**2).sum(axis=1).max(axis=0)
        take=(dot>0)&(dot**2>best(self.one,2,v))
        use=use[take]
        out[0,use]=peak[use]
        if not len(use):
            return peak,ph,*out
        v=np.ascontiguousarray(v[:,take])
        better=dot[take]**2>best(self.two,4,v)
        # A fixed winner, with no phase refit after any projection.
        scores=[]
        for k in range(16):
            b=[]
            for t,_,_,extra in self.parts:
                R,z=extra[k]
                b.append(np.einsum('ij,ij->j',z[:,ph[use]],unit(R@v[t])))
            scores.append(self.half(np.array(b)))
        out[1,use]=np.minimum(out[0,use],np.min(scores[:15],axis=0))
        out[2,use]=np.where(better,out[1,use],-np.inf)
        out[3,use]=np.minimum(out[2,use],scores[15])
        return peak,ph,*out

    def scramble(self,y,rng,M=19999):
        vec=self.raw(y[:,None])[:,0]
        offsets=rng.integers(0,32,size=(M,self.B))
        halves=np.zeros((2,M,32))
        for i,x in enumerate(vec):
            halves[int(i>=self.h)]+=np.take(np.tile(x,2),offsets[:,i,None]+J)
        return np.minimum(halves[0]/np.sqrt(self.h),halves[1]/np.sqrt(self.B-self.h)).max(axis=1)
