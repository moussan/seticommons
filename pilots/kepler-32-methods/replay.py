"""Reproduce the real pilot, deterministic counterexamples and drift diagnostics."""
import numpy as np
from catalogue import sample, dump
from detector import Detector, WORD, J, TRIPLE, unit, residualizer

def thresholds():
    data,flow=sample()
    dump('selection',[flow])
    rng=np.random.default_rng(20261220)
    null=np.zeros(19999)
    rows=[];leak=[]
    for k,t in data.items():
        d=Detector(t)
        y=t[:,1:2]
        null=np.maximum(null,d.scramble(y[:,0],rng))
        raw,ph,*v=d.evaluate(y)
        rows.append(dict(koi=k,B=d.B,n=len(y),score=raw[0],phase=ph[0]))
        for sl,P,z,_ in d.parts:
            j=d.n[sl]%32
            x=(j-15.5)/15.5
            Q=residualizer(np.c_[x**0,x,x**2,x**3,x**4,(-1.)**j])
            row=dict(koi=k,block=d.n[sl][0]//32,valid=len(j))
            for r in (2,3,4):
                a=x**r
                row['cosine_'+str(r)]=abs(z[:,0]@unit(P@a))
                row['max_phase_'+str(r)]=np.max(abs(z.T@unit(P@a)))
                row['quartic_residual_'+str(r)]=np.linalg.norm(Q@a)
            row['min_retained_code_norm']=np.min(np.linalg.norm(Q@d.c[sl],axis=0)/
                                                   np.linalg.norm(P@d.c[sl],axis=0))
            leak.append(row)
    dump('drift',leak)
    ordered=np.sort(null)
    cut=ordered[-200]
    for a in rows:
        a['at_least']=int((null>=a['score']).sum())
        a['rotation_diagnostic']=(1+a['at_least'])/20000
    dump('observed',rows)
    assert max(r['score'] for r in rows)<cut
    # Check strict inequality, including a tied null and scores between order statistics.
    for arr in (ordered, np.round(ordered,3)):
        s=np.r_[arr,np.nextafter(arr,np.inf),np.nextafter(arr,-np.inf)]
        assert np.array_equal(s>arr[-200],(20000-np.searchsorted(arr,s,side='left'))<=200)
    dump('cutoff',[dict(cut_gt=cut,next_value=ordered[-199],equal_hits=sum(null>=cut),
                         strictly_greater=sum(null>cut))])
    return cut

def benchmark(cut):
    data,_=sample()
    tests=[];fails=[];per=[]
    names=['screen','positive_single','remove_one','all_pairs','extra_triple']
    def run(d,k,Y,kind,depth,truth=None):
        peak,ph,*steps=d.evaluate(Y,cut)
        good=np.stack([peak]+steps)>cut
        row=dict(koi=k,trial=kind,parameter=depth,n=len(ph))
        row.update(dict(zip(names,good.sum(axis=1))))
        if truth is not None:
            row.update({'exact_'+nm:sum(m&(ph==truth)) for nm,m in zip(names,good)})
        if kind=='pair':
            for i in np.flatnonzero(good[-2]):
                fails.append(dict(koi=k,u=i//32,v=i%32,phase=ph[i],score=peak[i],
                                  weakest=steps[-2][i],additional=steps[-1][i]))
        return row
    for k,t in data.items():
        d=Detector(t);n=d.n[:,None];y=t[:,1:2]
        for A in (.005,.01,.02,.05,.1):
            per.append(run(d,k,y+A*d.c,'code',A,J))
        for f in (5,11,13,4.75,5.25,10.75,11.25,12.75,13.25):
            for mode,z in [('continuous',n),('reset',n%32)]:
                if mode=='reset' and f in (5,11,13):
                    continue
                tests.append(run(d,k,y+.05*np.sqrt(2)*np.cos(2*np.pi*(z*f+J)/32),mode,f))
        t1=np.cos(2*np.pi*(11*(n%32)+J.repeat(32))/32)
        t2=np.cos(2*np.pi*(13*(n%32)+np.tile(J,32))/32)
        tests.append(run(d,k,y+.05*(t1+t2),'pair',0))
        # A deliberately aligned three-frequency nuisance, translated over all 32 shifts.
        triple=sum(np.cos(2*np.pi*(n%32+J)*f/32+np.angle(np.fft.fft(WORD)[f])) for f in TRIPLE)
        tests.append(run(d,k,y+.05*np.sqrt(2/3)*triple,'aligned_three',0))
    dump('recoveries',per)
    dump('nuisance',tests)
    dump('pair_passes',fails)
    for group in (per,tests):
        sums=[]
        for mode,param in dict.fromkeys((a['trial'],a['parameter']) for a in group):
            agg={j:sum(a[j] for a in group if (a['trial'],a['parameter'])==(mode,param))
                 for j in list(group[0])[3:]}
            sums.append(dict(trial=mode,parameter=param,**agg))
        dump('total_'+group[0]['trial'],sums)
    return fails

def synthetic(cut):
    n=np.arange(192)
    d=Detector(np.c_[n,n*0])
    moments=[int(WORD@(J**i)) for i in range(6)]
    assert moments==[0]*5+[-122880]
    z=d.parts[0][2]
    assert np.allclose([z[:,i]@z[:,i+8] for i in (0,1,9)],[0,1/84,-1/84])
    spec=2*abs(np.fft.fft(WORD)/32)**2
    dump('spectrum',[dict(k=f,share=spec[f]) for f in range(1,16)])
    def scores(y):
        p,ph,*steps=d.evaluate(y,cut)
        return np.array([(x>cut).sum() for x in [p]+steps])
    count=np.zeros(5,int)
    for u in J:
        phase=np.array([np.full(1024,u),J.repeat(32),np.tile(J,32)])
        y=sum(np.cos(2*np.pi*((n[:,None]%32)*f+offset)/32) for f,offset in zip(TRIPLE,phase))
        count+=scores(.05*np.sqrt(2/3)*y)
    dump('synthetic',[dict(total=32**3,screen=count[0],positive_single=count[1],
                           remove_one=count[2],all_pairs=count[3],extra_triple=count[4])])
    print('complete blocks, 3 tones',count)

if __name__=='__main__':
    cut=thresholds()
    print('strict cutoff',cut,flush=True)
    print('paired false matches',len(benchmark(cut)),flush=True)
    synthetic(cut)
