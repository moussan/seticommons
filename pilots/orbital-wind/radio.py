"""J1012 pilot only. J1909 uses literature scalars only."""
import csv, hashlib, json, math, sys, tarfile
from pathlib import Path
from collections import defaultdict
import numpy as np
import erfa

GM,G,c,v=1.3271244e20,6.67430e-11,299792458.,3.e6
def g(z): return np.arccos(-z)/np.sqrt(1-z*z)
def budget(m,w,p,s,r,L):
    a=(GM*(m+w)*(p/(2*np.pi))**2)**(1/3)
    k=192*np.pi/5*(2*np.pi*GM/(p*c**3))**(5/3)*m*w/(m+w)**(1/3)
    rate=GM/G*(m+w)*k/(2*p)
    D=rate*(g(s)-g(-s))/(4*np.pi*1.6726219e-27*v*a*3.08567758e22)
    launch=rate*(GM*w/r+v*v/2)
    passive=L*(r/(2*a))**2
    eta=rate*v*c/L
    beta=np.sqrt(1-s*s)
    return dict(a_m=a,K_fs=k*1e15,W1=rate,D1=D,delay_us=D*4148.8,
                b_m=a*beta,Lsd=L,launch_W=launch,passive_W=passive,
                efficiency=launch/L,boost=launch/passive,eta=eta,
                cone_time_min=p*np.arccos(s)/(120*np.pi),
                balance_radius_a=np.sqrt(eta)/(1+np.sqrt(eta)),
                toy_f_at_tangency=(beta/(1-beta))**2/eta)

def evaluate(days,length,writer):
    cells=defaultdict(list)
    for (day,band),data in sorted(days.items()):
        cells[((day-53000)//length,band)].append(np.mean(data,axis=0))
    info=defaultdict(lambda:np.zeros(5))
    for (j,b),rows in cells.items():
        if len(rows)<3: continue
        y,x,z=(rows-np.mean(rows,axis=0)).T
        info[j]+=[len(rows),x@x,x@y,z@z,z@y]
    for j in sorted(info):writer.writerow([length,j,*info[j]])
    n,q,r,q0,r0=np.array([info[j] for j in sorted(info)]).T
    assert min(q)>0 and min(q0)>0
    J=len(info)
    k=next(k for k in range(1,J+1) if 20*sum(math.comb(J,i) for i in range(k,J+1))<=2**J)
    normal=np.random.default_rng(20261226).normal(size=(100000,J))
    groups=[]
    for offset in (0,1):
        slopes=sorted((r/q)[offset::2])
        nsub=len(slopes)
        order=next(k for k in range(1,nsub+1) if 20*sum(math.comb(nsub,i) for i in range(k,nsub+1))<=2**nsub)
        groups.append((nsub,order,slopes[order-1]))
    stress={}
    for rho in (0.,.3,.6):
        noise=normal.copy()
        for j in range(1,J):
            noise[:,j]=rho*noise[:,j-1]+np.sqrt(1-rho*rho)*normal[:,j]
        failed=[(noise[:,i::2]<0).sum(axis=1)>=groups[i][1] for i in (0,1)]
        stress[str(rho)]=[int(np.sum((noise<0).sum(axis=1)>=k)),int(np.sum(failed[0]&failed[1]))]
    return dict(blocks=J,days=int(n.sum()),fit=r.sum()/q.sum(),k=k,
                upper=float(sorted(r/q)[k-1]),control=r0.sum()/q0.sum(),
                alternating=groups,max_info=max(q)/sum(q),false_exclusions_per_100000=stress)

def main(archive):
    assert hashlib.sha256(archive.read_bytes()).hexdigest()=='27c21a7eb014ea2cdbeebc41d4d3c9ffce3bc55a72a648d2d6193cbcb5989209'
    with tarfile.open(archive,'r:gz') as tar:
        def lines(folder,ext):
            name='NANOGrav_12yv4/wideband/'+folder+'/J1012+5307_NANOGrav_12yv4.wb.'+ext
            return [v.split() for v in tar.extractfile(name).read().decode().splitlines() if v.strip()]
        pars={p[0]:p[1] for p in lines('par','gls.par') if len(p)>1}
        records=lines('tim','tim')
    def val(k):return float(pars[k].replace('D','E'))
    m,w=10.44*.174,.174
    p=86400*val('PB')
    a=(GM*(m+w)*(p/(2*np.pi))**2)**(1/3)
    s=c*val('A1')*(m+w)/(a*w)
    spin=4*np.pi**2*1e38*val('F0')*(-val('F1')-val('F0')*63.1e-15/p)
    out={'pilot':budget(m,w,p,s,.047*6.957e8,spin)}
    # Table 1 and WD radius in Liu et al., arXiv:2009.12544
    def target(i,j,l):
        return budget(1.492+i*.014,.209+j*.001,1.533449474305*86400,.998005+l*.000065,
                      .030*6.957e8,4*np.pi**2*1e38*2.60e-21/.00294710806976663**3)
    out['target']=target(0,0,0)
    out['corner_D1']=[target(i,j,l)['D1'] for i in (-1,1) for j in (-1,1) for l in (-1,1)]
    obs=[]
    for line in records:
        if line[0] in ('C','MODE','FORMAT') or '-pp_dm' not in line:continue
        def flag(k):return line[line.index('-'+k)+1]
        d,e=float(flag('pp_dm')),float(flag('pp_dme'))
        if np.isfinite(d) and np.isfinite(e) and e>0:obs.append((float(line[2]),flag('f'),d))
    t=np.array([r[0] for r in obs])
    l,b,e=np.deg2rad([val('LAMBDA'),val('BETA'),23.43929])
    vec=[np.cos(b)*np.cos(l),np.cos(b)*np.sin(l)*np.cos(e)-np.sin(b)*np.sin(e),
         np.cos(b)*np.sin(l)*np.sin(e)+np.sin(b)*np.cos(e)]
    j1,j2=erfa.taitt(*erfa.utctai(2400000.5,t))
    tdb=j1-2400000.5+j2+erfa.dtdb(j1,j2,t%1,0.,0.,0.)/86400
    pos=erfa.epv00(2400000.5,tdb)[1]['p']
    phi=((tdb+pos@vec*499.004783836/86400-val('TASC'))/val('PB'))%1
    def shape(ph):return g(s*np.sin(2*np.pi*ph))/(g(s)-g(-s))
    days=defaultdict(list)
    for (t0,b0,d),ph in zip(obs,phi):
        days[(int(t0),b0)].append([d,shape(ph),shape(ph+.25)])
    out['counts']=[len(obs),len(days)]
    with open('blocks.csv','w',newline='') as f:
        tab=csv.writer(f,lineterminator='\n')
        tab.writerow(['length','index','days','info','score','control_info','control_score'])
        for span in (180,360):
            d=evaluate(days,span,tab)
            d['upper_fraction']=max(0.,d['upper'])/out['pilot']['D1']
            d['guard_fraction']=max(0.,*(r[2] for r in d['alternating']))/out['pilot']['D1']
            out[str(span)]=d
    assert out['counts']==[554,277] and abs(out['180']['fit']+.0020853)<1e-7
    assert abs(out['pilot']['D1']-.2467183)<1e-7
    Path('summary.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]))
