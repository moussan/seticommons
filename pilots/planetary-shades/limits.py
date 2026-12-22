"""Minimum bolometric cost of a disk brightness. Only the response check needs a download."""
from pathlib import Path
import csv, hashlib, math, xml.etree.ElementTree as ET
from urllib.request import urlopen
import numpy as np

HERE=Path(__file__).resolve().parent
C2=14387.768775039337  # h*c/k, micron kelvin
SB=5.670374419e-8
UNIT=400.0
SUN=1361.0
SVO="https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=JWST/MIRI.F1500W"
DIGEST="10c9a1bdc7345d4a656030c621bb064c185e024f4e4222709dbc60a0059db3bd"

def band():
    file=Path("filter.xml")
    if not file.exists():
        with urlopen(SVO,timeout=45) as r:data=r.read(500000)
        with file.open("xb") as f:f.write(data)
    rows=[(float(t[0].text),float(t[1].text)) for t in ET.parse(file).iter("TR")]
    raw="".join(f"{x:.6f},{y:.10f}\n" for x,y in rows).encode()
    if hashlib.sha256(raw).hexdigest()!=DIGEST:raise ValueError("F1500W response differs")
    wave,q=np.array(rows).T
    wave=wave/10000
    # Trapezoidal wavelength integral of throughput times lambda B_lambda.
    widths=np.gradient(wave)
    widths[[0,-1]]*=.5
    return wave,q*widths/wave**4

def law(mode):
    wave,w=band() if mode=='band' else (np.array([14.87]),np.ones(1))
    a=C2/wave
    w=w/np.sum(w/np.expm1(a/UNIT))
    def spectral(T):
        temps=np.atleast_1d(T)
        out=[]
        with np.errstate(over='ignore',divide='ignore'):
            for i in range(0,len(temps),512):
                z=a[None,:]/temps[i:i+512,None]
                out.append(np.sum(w/np.expm1(z),axis=1))
        return np.concatenate(out)
    return spectral,float(np.sum(w/a))*UNIT

class Envelope:
    """Exact integration of the upper envelope of lines u*p-e on the retained grid."""
    def __init__(self,p,e,rj):
        slopes=[]; costs=[]; starts=[]
        for power,cost in zip(p.tolist(),e.tolist()):
            if slopes and power<=slopes[-1]:continue
            while slopes:
                cross=(cost-costs[-1])/(power-slopes[-1])
                if cross>starts[-1]:break
                slopes.pop(); costs.pop(); starts.pop()
            starts.append(cross if slopes else 0.0)
            slopes.append(power);costs.append(cost)
        self.u=np.array(starts)
        self.p=np.array(slopes); self.e=np.array(costs)
        self.rj=rj
        self.fsum=np.r_[0.,np.cumsum(self.p[:-1]*np.diff(self.u**2))]
        self.esum=np.r_[0.,np.cumsum(self.e[:-1]*np.diff(self.u))]
    def value(self,L):
        # For T >= 4000 K the line is nonpositive by the Rayleigh-Jeans bound.
        assert 0<L and L*self.rj < (4000/UNIT)**3
        i=np.searchsorted(self.u,L,'right')-1
        f=(self.fsum[i]+self.p[i]*(L**2-self.u[i]**2))/L**2
        e=2*(self.esum[i]+self.e[i]*(L-self.u[i]))/L
        return f,e
    def solve(self,target,which=0):
        lo,hi=0.,32.
        assert self.value(hi)[which]>target
        for _ in range(65):
            mid=(lo+hi)/2
            if self.value(mid)[which]<target:lo=mid
            else:hi=mid
        return hi,*self.value(hi)
    def lower(self,target):
        L,f,e=self.solve(target)
        return e+L*(target-f),L

def hulls(mode,step):
    S,rj=law(mode)
    grid=np.arange(0,4000+step/2,step)
    p=S(grid); e=(grid/UNIT)**4
    return S,Envelope(p[1:],e[:-1],rj),Envelope(p,e,rj)

def scenarios():
    with (HERE/'inputs.csv').open() as f:
        for row in csv.DictReader(f):
            p=row['planet'];model=int(row['model'])
            for n in range(3):
                T=float(row['Tb_K'])-n*float(row['Tb_error_K'])
                A=float(row['a_over_R'])-n*float(row['axis_error'])
                star=float(row['Teff_K'])+n*float(row['Teff_error_K'])
                irr=star/math.sqrt(A)
                yield p,model,n,T,irr

def run(mode,step):
    S,lower,upper=hulls(mode,step)
    rows=[]
    for p,m,n,T,irr in scenarios():
        f=S(T)[0]
        cost,dual=lower.lower(f)
        L,flux,feasible=upper.solve(f)
        assert flux>=f-1e-12 and feasible>=cost-1e-10
        incoming=(irr/UNIT)**4
        minimum=cost/incoming
        # Relaxed grid gives an upper bound on blackbody brightness at half power.
        z,g,h=lower.solve(incoming/2,1)
        max_flux=g+(incoming/2-h)/z
        rows.append(dict(planet=p,model=m,stress=n,spectrum=mode,step_K=step,
            Tb_K=T,Tirr_K=irr,stellar_Wm2=SB*irr**4,min_power_fraction=minimum,
            feasible_fraction=feasible/incoming,bracket_width=(feasible-cost)/incoming,
            shade_ceiling=1-minimum,half_excluded=int(minimum>.5),
            three_quarters_excluded=int(minimum>.25),
            earth_shade_needed=1-SUN/(SB*irr**4),earth_excluded=int(cost*SB*UNIT**4>SUN),
            missing_heat_half=max(0.,minimum-.5),brightness_factor_half=f/max_flux,
            uniform_disk_fraction=2*(T/irr)**4,dual_L=dual))
    return rows

def save(filename,rows):
    with open(filename,'w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        for r in rows:
            out.writerow({k:(f'{v:.10g}' if isinstance(v,float) else v) for k,v in r.items()})

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--mono-only',action='store_true',help='Skip the response download and band rows')
    args=parser.parse_args()
    rows=[];checks=[]
    for mode in (('mono',) if args.mono_only else ('mono','band')):
        a=run(mode,.25); b=run(mode,.0625)
        for x,y in zip(a,b):
            assert x['min_power_fraction']<=y['min_power_fraction']+1e-10
            assert x['feasible_fraction']>=y['feasible_fraction']-1e-10
        checks.extend(a);rows.extend(b)
    save('limits.csv',rows);save('coarse.csv',checks)
    print('Largest interval width',max(r['bracket_width'] for r in rows))
