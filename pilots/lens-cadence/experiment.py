"""2018 only. Measured sampling and uncertainty, conditional signal injections."""
from sample import select
import numpy as np
import erfa, math, csv, hashlib, itertools
from pathlib import Path


def sky(s):
    a,b,c=map(float,s.split(':'))
    return np.deg2rad(np.sign(a)*(abs(a)+b/60+c/3600))

def earth(t):
    # Approximate HJD as TDB in the Earth trajectory. Heliocentric position in au.
    return erfa.epv00(2450000.,t)[0]

def signal(u,f,word):
    A=(u*u+2)/u/np.sqrt(u*u+4)
    return A-f*sum(np.clip((.055-np.abs(u-q))/.015,0,1)*(A+k)/2
                   for k,q in zip(word,[.3,.5,.7]))

def run(row,rng,N=200):
    num,t0,E,b,*_,ra,dec,field=row
    data=[]
    for s in 'ACS':
        t,y,z=np.loadtxt(num+s+'.pysis',usecols=(0,1,2)).T
        ok=np.isfinite(t+y+z)&(z>0)&(np.abs(t-t0)<=3*E)
        data.append((t[ok],-y[ok],z[ok]))
    t,y,err=(np.concatenate(x) for x in zip(*data))
    site=np.repeat(np.arange(3),[len(v[0]) for v in data])
    dt=t-t0
    a,d=15*sky(ra),sky(dec)
    e=np.array([-np.sin(a),np.cos(a),0])
    n=np.array([-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)])
    ref=earth(t0)
    dx=-(earth(t)['p']-ref['p']-dt[:,None]*ref['v'])
    dn,de=dx@n,dx@e
    def impact(p,q):
        return np.hypot(dt/E+p*dn+q*de,b+p*de-q*dn)
    u=impact(0,0)
    target=(1,-1,1)
    base=signal(u,0,target)
    # Determine only the injection scale from real flux. Estimation is conditional.
    amp=np.zeros(len(t))
    for j in range(3):
        m=site==j
        if m.sum()<10: return [num,len(t),'short']
        X=np.column_stack([base[m],np.ones(m.sum())])
        amp[m]=np.linalg.lstsq(X/err[m,None],y[m]/err[m],rcond=None)[0][0]
    if np.min(amp)<=0:return [num,len(t),'scale']
    sigma=np.hypot(err,.01*amp*base)
    def coverage(r):
        hits=[(np.abs(r-q)<=.04)&(sg*dt>0) for sg in (-1,1) for q in (.3,.5,.7)]
        return (min(int(z.sum()) for z in hits),min(len(set((3*np.floor(t[z])+site[z]).tolist())) for z in hits))
    cnt,distinct=coverage(u)
    if cnt<4 or distinct<2:return [num,len(t),'sparse',cnt,distinct]
    bank=[(0.,0.)]+[(.2*np.cos(th),.2*np.sin(th)) for th in np.arange(8)*np.pi/4]
    # Fit the constant and source scale separately for each site by projection.
    templates=[]; labels=[]; valid=[]
    for p,q in bank:
        h=impact(p,q)
        cv=coverage(h)
        for f in (0.,.1,.2):
            for word in (list(itertools.product([-1,1],repeat=3)) if f else [(0,0,0)]):
                templates.append(signal(h,f,word))
                labels.append(0 if not f else 1 if word==target else 2)
                valid.append(cv[0]>=4 and cv[1]>=2)
    templates=np.array(templates)
    labels=np.array(labels)
    masks=[np.flatnonzero(site==j) for j in range(3)]
    bases=[]
    for I in masks:
        H=templates[:,I]/sigma[I]
        const=1/sigma[I]
        const/=np.linalg.norm(const)
        H-=np.outer(H@const,const)
        bases.append(H/np.linalg.norm(H,axis=1)[:,None])
    def detect(arr):
        score=sum(np.maximum(H@(arr[I]/sigma[I,None]),0)**2 for H,I in zip(bases,masks))
        peak=[np.max(score[labels==j],axis=0) for j in range(3)]
        win=np.flatnonzero(labels==1)[np.argmax(score[labels==1],axis=0)]
        return (peak[1]-peak[0]>=64)&(peak[1]-peak[2]>=9)&np.array(valid)[win]
    real=int(detect(y[:,None])[0])
    noise=sigma[:,None]*rng.normal(size=(len(t),N))
    phase=rng.uniform(0,2*np.pi,N)
    tests=[]
    for parallax in (0.,.2):
        traj=impact_matrix(dt/E,b,dn,de,parallax,phase)
        for f,word in [(0.,target),(.1,target),(.2,target),(.2,(1,1,1))]:
            trials=amp[:,None]*signal(traj,f,word)+noise
            tests.append(int(sum(detect(trials))))
    # A second, conditional stress test for correlated noise and catalogue drift.
    gen=np.random.default_rng(20261226+int(num))
    residual=y-amp*base
    for I in masks:
        residual[I]-=np.average(residual[I],weights=err[I]**-2)
    _,idx=np.unique(np.floor(t/5),return_inverse=True)
    signs=gen.choice([-1.,1.],size=(max(idx)+1,N))
    residuals=signs[idx]*residual[:,None]
    theta=gen.uniform(0,2*np.pi,N)
    delta=gen.uniform(-.005,.005,N)
    scale=gen.uniform(.98,1.02,N)
    impact0=b+gen.uniform(-.005,.005,N)
    trajectory=np.hypot((dt[:,None]/E-delta)/scale
                  +np.outer(dn,.2*np.cos(theta))+np.outer(de,.2*np.sin(theta)),
                  impact0+np.outer(de,.2*np.cos(theta))-np.outer(dn,.2*np.sin(theta)))
    for f,word in [(0.,target),(.1,target),(.2,target),(.2,(1,1,1))]:
        tests.append(int(sum(detect(amp[:,None]*signal(trajectory,f,word)+residuals))))
    return [num,len(t),'usable',cnt,distinct,real,*tests]

def impact_matrix(x,b,dn,de,p,phase):
    pn,pe=p*np.cos(phase),p*np.sin(phase)
    return np.hypot(x[:,None]+np.outer(dn,pn)+np.outer(de,pe),
                    b+np.outer(de,pn)-np.outer(dn,pe))

if __name__=='__main__':
    rows=select()
    print('eligible',len(rows))
    rng=np.random.default_rng(20261226)
    header='id n status min_points min_site_days observed null0 target10_0 target20_0 major20_0 null2 target10_2 target20_2 major20_2 null_stress target10_stress target20_stress major20_stress'.split()
    with open('trials.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header)
        for row in rows[:12]:
            rec=run(row,rng)
            print(rec,flush=True)
            w.writerow(rec+['']*(len(header)-len(rec)))
    files=[Path('idx4')]+[Path(row[0]+j+'.pysis') for row in rows[:12] for j in 'ACS']
    Path('inputs.sha256').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n' for p in files))
