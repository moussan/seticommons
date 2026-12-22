"""Post-pilot internal stress audit; never reads or downloads the PEWDD holdout.

Run: python stress_audit.py [path-to-white-dwarfs-directory] [out-directory]
Requires NumPy 2.3.5, Python 3.12. Uses exactly the archived selected pilot rows.
"""
from pathlib import Path
import csv, hashlib, json, math, sys
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent
OUT = Path(sys.argv[2]) if len(sys.argv)>2 else HERE
EXPECTED = {
    'audit_results.csv': '10175310339e77663fc375ac1b6e48de39cc90414560c441e95afef00f5ca0fa',
    'bounds.csv': '90f6d51932e0b5b8caa76a2111b7db8de353771593b1c1dc7c9873d6d176f98b',
    'partition.json': '0f91c221696afc817b6dccbdaba9bc0c6d6447a0b538b7f8338c35b822e44fbf',
}
for name,h in EXPECTED.items():
    assert hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()==h, name

def read(name):
    with (SOURCE/name).open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))
def write(name, records):
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/name).open('w', newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n')
        w.writeheader(); w.writerows(records)
def detect(r,e):
    return r[e+'_det']=='True'
def usable(r,e):
    return r[e+'_use']=='True'
def f(r,k):
    return float(r[k]) if r[k] else math.nan
def log_ratio_upper(r,x,y):
    assert detect(r,y) and usable(r,x)
    return f(r,x)-f(r,y)+2*(max(0.,f(r,x+'_err'))+f(r,y+'_err'))
def ratio_ref(cr_mass=18., ni_mass=8.):
    return {'Cr': cr_mass/51.9961/((100-cr_mass-ni_mass)/55.845),
            'Ni': ni_mass/58.6934/((100-cr_mass-ni_mass)/55.845)}

a=sorted(read('audit_results.csv'),key=lambda r:r['source'])
b={r['source_id']:r for r in read('bounds.csv')}
p=json.loads((SOURCE/'partition.json').read_text())
assert len(a)==len(b)==len({r['source'] for r in a})==37
assert p['reserved_ids']==477 and p['pilot_ids']==892
assert set(b)=={r['source'] for r in a}
assert all(int(hashlib.sha256(r['source'].encode('ascii')).hexdigest(),16)%3 for r in a)

ref=ratio_ref()
def upper(r,extra=0.,cr_mass=18.,mode='all'):
    R=ratio_ref(cr_mass)
    terms=[10**(log_ratio_upper(r,x,'Fe')+extra)/Rx for x,Rx in R.items()
           if usable(r,x) and (mode=='all' or detect(r,x))]
    return min(1.,*terms) if terms else math.nan

for r in a:
    assert math.isclose(upper(r),float(b[r['source']]['u2']),rel_tol=1e-10)
    assert b[r['source']]['Cr_type']==('detection' if detect(r,'Cr') else 'limit')
    assert detect(r,'Fe')
assert sum(upper(r)<.5 for r in a)==25
assert sum(upper(r)<.5 for r in a if detect(r,'Cr'))==23

# All stress axes are diagnostics, not new candidate criteria.
# A shift of +delta dex represents a possible upward systematic correction
# to every companion/Fe ratio, in addition to the published rectangle.
offsets=[]
for delta in (0.,.1,.2,.3,.4,.5,.6):
    for mode,rs in [('all_usable',a),('Cr_detection_only',[r for r in a if detect(r,'Cr')])]:
        uu=[upper(r,delta,mode='all' if mode=='all_usable' else 'detections') for r in rs]
        offsets.append({'extra_ratio_dex':delta,'ratio_multiplier':f'{10**delta:.8f}',
                        'sample':mode,'excluded':sum(u<.5 for u in uu),'n':len(rs)})
write('offset-stress.csv',offsets)

# Explore alternative chromium mass fractions, keeping Ni at 8 wt% and Fe
# as the complement. Not a scan for candidates or a reinterpretation of the benchmark.
compositions=[]
for cm in (10.,12.,15.,18.,21.,24.):
    for delta in (0.,.3):
        uu=[upper(r,delta,cm) for r in a]
        compositions.append({'Cr_mass_percent':cm,'Ni_mass_percent':8.,'Fe_mass_percent':92.-cm,
                             'extra_ratio_dex':delta,'excluded':sum(u<.5 for u in uu),'n':len(uu)})
write('composition-stress.csv',compositions)

# Carrier minimal surviving ratio; for chromite and daubreelite Cr atoms in
# any packet initially bring two O or two S atoms. Use the weaker transfer
# factor for either carrier, assuming linear independent settling.
# Compare to the observed upper rectangle. Unknown positive lifetimes are
# "unevaluable", not a pass. This is post-pilot and not a revised selection.
carrier=[]
for r in a:
    if b[r['source']]['full_panel']!='True': continue
    assert detect(r,'Cr') and usable(r,'O') and usable(r,'S')
    uc=sum(10**log_ratio_upper(r,e,'Cr') for e in ('O','S'))
    assert math.isclose(uc,float(b[r['source']]['OS_Cr_high']),rel_tol=1e-10)
    tau=[f(r,e+'_t') for e in ('Cr','O','S')]
    for t in (0.,1.,3.,None):
        if t==0: floor=2.
        elif all(math.isfinite(q) and q>0 for q in tau):
            # t in Cr e-folds; none = unbounded age
            rels=[tau[0]/x for x in tau[1:]]
            floor=(0. if max(rels)>1 else 2.) if t is None else 2*math.exp(min(0.,*(t*(1-rho) for rho in rels)))
        else: floor=math.nan
        carrier.append({'age_Cr_lifetimes':'unbounded' if t is None else t,
                        'available':int(math.isfinite(floor)),
                        'excludes_two_carriers':int(uc<floor)})
carrier_counts=[]
for t in (0.,1.,3.,'unbounded'):
    rr=[r for r in carrier if r['age_Cr_lifetimes']==t]
    carrier_counts.append({'age_Cr_lifetimes':t,'n_full_panels':len(rr),
                           'evaluable':sum(r['available'] for r in rr),
                           'excludes_two_carriers':sum(r['excludes_two_carriers'] for r in rr)})
assert len(carrier_counts)==4 and carrier_counts[0]['n_full_panels']==6
write('carrier-settling.csv',carrier_counts)

# Conditional simulations of false exclusion of true f=0.5 in a fresh
# mixture. Use only actual positive-error detections, with the same
# heteroscedastic standard deviations; ignore upper limits because the
# censoring likelihood is unknown. At the boundary assume no background
# Cr or Ni (worst case for false exclusion if errors are additive in log).
# Equicorrelation is a diagnostic, not an estimate of stellar covariance.
n=50000
RNG=np.random.default_rng(20261222)
sims=[]
rs=[r for r in a if detect(r,'Cr')]
for rho in (-.2,0.,.5,.9):
    cov=np.full((3,3),rho)
    np.fill_diagonal(cov,1.)
    L=np.linalg.cholesky(cov)
    for bias in (0.,-.2,-.3):
        counts=[]; lower=[]; upper_union=[]
        for r in rs:
            z=RNG.standard_normal((n,3))@L.T
            es=np.array([f(r,'Fe_err'),f(r,'Cr_err'),
                         f(r,'Ni_err') if detect(r,'Ni') else 0.])
            errs=z*es
            # at f=.5, log10(Rx/ref_x)=log10(.5); the added ratio
            # residual plus the rectangular allowance must be negative to exclude.
            cr=errs[:,1]-errs[:,0]+bias+2*(es[1]+es[0])
            uncertain=cr<0.
            if detect(r,'Ni'):
                ni=errs[:,2]-errs[:,0]+bias+2*(es[2]+es[0])
                uncertain|=ni<0.
            counts.append(int(uncertain.sum()))
            # Marginal analytic normal probabilities give an independent
            # Fréchet interval for P(Cr fails OR Ni fails), valid for
            # any dependence between these two ratio events.
            pr=[]
            for j,e in ((1,'Cr'),(2,'Ni')):
                if not detect(r,e): continue
                sd=math.sqrt(es[j]**2+es[0]**2-2*rho*es[j]*es[0])
                zcut=(-bias-2*(es[j]+es[0]))/sd
                pr.append(.5*math.erfc(-zcut/math.sqrt(2)))
            lower.append(max(pr)); upper_union.append(min(1.,sum(pr)))
        low=sum(lower)/len(rs); high=sum(upper_union)/len(rs)
        freq=sum(counts)/(len(rs)*n)
        # 6 times the worst-case standard error of a pooled Bernoulli
        # mean is a conservative numerical consistency tolerance.
        tol=6*.5/math.sqrt(len(rs)*n)
        assert low-tol<=freq<=high+tol,(rho,bias,low,high,freq)
        sims.append({'rho':rho,'bias_companion_Fe_dex':bias,'stars':len(rs),'trials_per_star':n,
                     'false_exclusions':sum(counts),'trials_total':n*len(rs),
                     'mean_percent':f'{100*sum(counts)/(n*len(rs)):.6f}',
                     'max_single_star_percent':f'{100*max(counts)/n:.6f}',
                     'analytic_lower_percent':f'{100*low:.6f}',
                     'analytic_upper_percent':f'{100*high:.6f}'})
write('conditional-errors.csv',sims)
print('All 37 archived per-star expanded bounds agree. Holdout unopened.')
for dataset in (offsets,compositions,carrier_counts,sims):
    for row in dataset: print(row)
