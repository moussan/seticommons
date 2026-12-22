"""Conditional power of the full 31-delay randomization test."""
import numpy as np
from echo import load,select,scores,LAGS,W,save,mad

def counts(samples,shifts):
    # Median >= observed maximum iff 4 of 7 rows exceed it at a
    # common lag, including ties. Encode all 31 lags in one uint32.
    cut=np.median(samples,axis=1).max(axis=1)
    mask=(samples>=cut[:,None,None])
    weights=1<<np.arange(31,dtype=np.uint32)
    bits=mask.astype(np.uint32)@weights
    a=b=c=0
    for i in range(7):
        row=bits[:,i,None]
        rot=shifts[:,:,i]
        x=((row>>rot)|(row<<(31-rot)))&np.uint32(2**31-1)
        carry=a&x
        a=a^x
        c=c|(b&carry)
        b=b^carry
    return (c!=0).sum(axis=1)

def make_echo(p,e):
    # Copy the local excess from the seven direct samples, then
    # smoothly taper the last value on a ten-minute timescale.
    u=p[e[:,None]+W]-np.mean(p[e[:,None]+np.arange(-2,0)],axis=1)[:,None]
    def pulse(offset):
        return np.where(offset<-2,0.,u[np.arange(7)[:,None,None],
            np.clip(offset+2,0,6)]*np.exp(-np.maximum(offset-4,0)/5))
    return pulse

def run():
    d=load()
    t,c,g,p,s=d
    e=select(d)[0]
    y,n,h,_=scores(p,e,g)
    sd=mad(np.diff(p)[g[:-1]&g[1:]])/np.sqrt(2)
    pulse=make_echo(p,e)
    seed=2007607
    rng=np.random.default_rng(seed)
    rows=[]
    runs=2000
    for mode in ['fixed','jitter','partial']:
        for scale in ([0.,.01,.025,.05,.075,.1,.15,.2,.3,.5] if mode=='fixed'
                      else [.05,.1,.2,.3,.5]):
            detected=localized=both=0
            for batch in range(runs//100):
                delay=rng.integers(15,46,(100,1))
                actual=delay+ (rng.integers(-1,2,(100,7)) if mode=='jitter' else np.zeros((100,7),int))
                fraction=np.full((100,7),scale)
                if mode=='partial':
                    missed=rng.random((100,7)).argsort(axis=1)[:,:2]
                    fraction[np.arange(100)[:,None],missed]=0
                raw=pulse(LAGS[None,None,:,None]+W-actual[:,:,None,None])
                signal=np.einsum('bijk,ik->bij',raw,h)/sd
                if mode=='fixed':
                    assert np.allclose(signal[np.arange(100),:,delay[:,0]-15],n)
                starts=rng.integers(31,size=(100,7,1))
                bg=y[np.arange(7)[None,:,None],(starts+np.arange(31))%31]
                data=bg+fraction[:,:,None]*signal
                shifts=rng.integers(0,31,(100,999,7),dtype=np.uint32)
                hits=counts(data,shifts)
                if batch==0:
                    # Brute-force cross-check of bit arithmetic on the first case.
                    z=data[0][np.arange(7)[None,:,None],(shifts[0,:,:,None]+np.arange(31))%31]
                    assert (np.median(z,axis=1).max(axis=1)>=np.median(data[0],axis=0).max()).sum()==hits[0]
                ok=(1+hits)<=10
                close=abs(np.median(data,axis=1).argmax(axis=1)+15-delay[:,0])<=1
                detected+=int(ok.sum())
                localized+=int((ok&close).sum())
                left=np.median(data[:,:4],axis=1).argmax(axis=1)
                right=np.median(data[:,4:],axis=1).argmax(axis=1)
                both+=int((ok&close&(left==right)&(left==np.median(data,axis=1).argmax(axis=1))).sum())
            rows.append(dict(mode=mode,fraction=scale,seed=seed,trials=runs,rotations=999,
                      significant=detected,significant_close=localized,same_split_peak=both,
                      scan_rate=detected/runs,recovery=localized/runs,split_recovery=both/runs))
    save('recovery',rows)

if __name__=='__main__':
    run()
