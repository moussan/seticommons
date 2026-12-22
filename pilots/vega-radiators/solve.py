"""Vega pilot. Discrete feasible mixtures and continuous upper bounds."""
from pathlib import Path
import csv
from dataclasses import dataclass,replace
import numpy as np
from scipy.special import j0,j1
from scipy.optimize import linprog

ROOT=Path(__file__).resolve().parent
B,W=np.loadtxt(ROOT/'weights.csv', delimiter=',',skiprows=1).T
W=W/W.sum()
with (ROOT/'summary.csv').open() as file:
    S={k:float(v) for k,v in next(csv.DictReader(file)).items()}
MAS=np.pi/(180*3600000)
STAR=9550.
K=2.12
C=14387.768775039337

@dataclass(frozen=True)
class Config:
    shift:float=2.
    error:str='diagonal'
    diameter:float=3.202
    scale:float=1.
    band:tuple=(K,)
    cut:float=1000.
    use:str='both'
    null:float=.002
    phot:float=.012
    intensity:float=S['mean_amplitude']

def save(name,rows):
    with open(name+'.csv','w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.12g') if isinstance(v,float) else v
                             for k,v in row.items()})

def color(t,wave):
    # Ring/star contrast ratio at wave divided by its value at 2.12 microns.
    return (np.expm1(C/(wave*STAR))/np.expm1(C/(K*STAR)) *
            np.expm1(C/(t*K))/np.expm1(C/(t*wave)))

def radius(t,c):
    return (c.diameter/4)*c.scale*(STAR/t)**2

def observables(t,c):
    r=radius(t,c)
    g=np.exp(np.log(.03)*(r/1000)**2)
    vstar=0.
    ring=np.zeros_like(r)
    flux=np.zeros_like(r)
    for wave in c.band:
        a=np.pi*MAS*B*1e6/wave
        x=a*c.diameter
        vstar+=W@(2*j1(x)/x)
        q=g*color(t,wave)
        ring+=q*(W@j0(2*a[:,None]*r))
        flux+=q
    n=len(c.band)
    transmission=(1-j0(2*np.pi*4*MAS*r/10.6e-6))/2
    return vstar/n,ring/n,flux/n,transmission

def box(c):
    return (c.intensity+c.shift*S[c.error], c.null+c.shift*.007,
            c.phot+c.shift*.05)

def constraints(t,c):
    h,n,p=box(c)
    star,ring,flux,tr=observables(t,c)
    loss=h*flux-ring
    d=star-h
    assert np.min(loss)>0 and d>0 and n>0 and p>0
    null=d*color(t,10.6)*((1+n)*tr-n)-n*loss
    phot=d*color(t,12)-p*loss
    return np.array([null,phot]),loss,d

def upper(t,c,y):
    # For each adjacent pair form lower bounds on the two constraint
    # coefficients everywhere between the endpoints. |J0'| <= 1.
    h,n,p=box(c)
    a,b=t[:-1],t[1:]
    high,low=radius(a,c),radius(b,c)
    mid=(high+low)/2
    half=(high-low)/2
    vmax=0.
    loss_upper=np.zeros_like(mid)
    gmax=np.exp(np.log(.03)*(low/1000)**2)
    for wave in c.band:
        z=np.pi*MAS*B*1e6/wave
        x=z*c.diameter
        vmax+=W@(2*j1(x)/x)
        jmin=W@j0(2*z[:,None]*mid)-2*(W@z)*half
        qmax=np.maximum(color(a,wave),color(b,wave))
        loss_upper+=gmax*qmax*np.maximum(0.,h-jmin)
    d=vmax/len(c.band)-h
    loss_upper/=len(c.band)
    phase=2*np.pi*4*MAS/10.6e-6
    tr_low=np.maximum(0.,(1-j0(phase*mid)-phase*half)/2)
    fac=(1+n)*tr_low-n
    null=d*np.minimum(color(a,10.6)*fac,color(b,10.6)*fac)-n*loss_upper
    phot=d*color(b,12)-p*loss_upper
    return min(1.,np.max((a<=c.cut).astype(float)-y[0]*null-y[1]*phot))

def optimize(c,step=.25):
    t=np.arange(800.,2400.+step/2,step)
    cold=(t<=c.cut).astype(float)
    mat,loss,d=constraints(t,c)
    use={'both':[0,1],'null':[0],'phot':[1]}[c.use]
    opt=linprog(-cold,A_ub=mat[use],b_ub=np.zeros(len(use)),A_eq=[np.ones(len(t))],
                b_eq=[1.],bounds=(0,None),method='highs',
                options={'primal_feasibility_tolerance':1.e-10,'dual_feasibility_tolerance':1.e-10})
    if not opt.success:
        raise ValueError(opt.message)
    w=opt.x
    y=np.zeros(2)
    y[use]=-opt.ineqlin.marginals
    assert min(y)>=0 and max(mat[use]@w)<1.e-8
    # Use a finer independent partition only for the continuous bound.
    ub=upper(np.linspace(800,2400,64001),c,y)
    assert ub+1.e-8>=-opt.fun
    f=d/(loss@w)
    pts=w>1.e-10
    tx,wx=t[pts],w[pts]
    star,ring,flux,tr=observables(tx,c)
    v=(star+f*(ring@wx))/(1+f*(flux@wx))
    q=f*color(tx,10.6)*wx
    null=(q@tr)/(1+q@(1-tr))
    phot=f*color(tx,12)@wx
    h,n,p=box(c)
    assert abs(v-h)<1.e-8
    assert c.use=='phot' or null<n+1.e-8
    assert c.use=='null' or phot<p+1.e-8
    result=dict(cool_share=-opt.fun,upper_bound=ub,total_K_ratio=f,
                stellar_visibility=star,amplitude=v,source_null=null,phot12=phot,
                null_multiplier=y[0],phot_multiplier=y[1])
    return result,[(temp,radius(temp,c),weight) for temp,weight in zip(tx,wx)]

def cases():
    base=Config()
    yield 'primary',base
    for label,change in [
        ('one_error',dict(shift=1.)),('three_errors',dict(shift=3.)),
        ('calibrators',dict(error='calibrators')),('night',dict(error='night')),('shared',dict(error='shared')),
        ('smaller_star',dict(diameter=3.182)),('larger_star',dict(diameter=3.222)),
        ('short_K',dict(band=(2.09,))),('long_K',dict(band=(2.15,))),
        ('band_proxy',dict(band=tuple(np.linspace(1.94,2.34,21)))),
        ('inner',dict(scale=.75)),('outer',dict(scale=1.1)),
        ('null_only',dict(use='null')),('phot_only',dict(use='phot')),
        ('cut900',dict(cut=900)),('cut1100',dict(cut=1100)),('cut1200',dict(cut=1200)),
        ('cut1300',dict(cut=1300)),('cut1500',dict(cut=1500))]:
        yield label,replace(base,**change)

if __name__=='__main__':
    results,points=[],[]
    for name,c in cases():
        r,pts=optimize(c)
        results.append(dict(case=name,**r))
        points.extend(dict(case=name,kelvin=t,radius_mas=rad,K_share=w) for t,rad,w in pts)
        print(name,round(r['cool_share'],5),round(r['upper_bound'],5),pts if name=='primary' else '')
    save('limits',results)
    save('witnesses',points)
