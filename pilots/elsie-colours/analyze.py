"""Elsie colour budgets. Independent analysis, Moussa El Najmi with OpenAI Codex.
Runs offline. See README.md for sources, scope and derivation.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, linprog, least_squares
from scipy.stats import chi2, norm

OUT = Path(__file__).resolve().parent
B, R, I, K = 436.1, 621.5, 754.5, 2200.0  # nm, K is prospective
P = math.log(I/R) / math.log(I/B)
# Boyajian et al., Fig 7 and Sec 3.2. Bodman et al., Table 1, Elsie dip-only.
# Conservatively use the larger asymmetric r' error for the repeat reduction.
LCO = {"original": (1.940, 1.310, .060, .040),
       "dip-only": (1.665, 1.292, .090, .070),
       # cenobyte, SETI Commons C-00163, all reference nights, plotted and scaled.
       "C163-plotted": (1.92,1.22,.14,.09),
       "C163-scaled": (1.92,1.22,.21,.14)}
# Deeg et al., Table 1, pointing 3. Depth and standard error in parts per thousand.
GTC = np.array([556., 618., 709., 792., 868.])
D = np.array([12.1, 9.9, 6.4, 5.2, 5.7])
SE = np.array([.8, .8, 1., 1., .9])
# Aggregate quantities from normalisation pairs 6+7 and 15+16.
# Columns = mean relative flux and sum of squared per-pointing errors (ppt^2).
REF = {"early": (np.array([.99725,.9998,1.0003,1.00025,1.0009]),
                 np.array([3.94,2.,5.49,4.10,3.65])),
       "late": (np.array([1.00275,1.0002,.99965,.99975,.9991]),
                np.array([3.94,4.25,3.25,8.45,5.20]))}
N = 100_000

def save(name, cols, rows):
    with (OUT/(name+'.csv')).open('w', newline='', encoding='utf8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(cols.split())
        for row in rows:
            w.writerow([format(x,'.10g') if isinstance(x, (float,np.floating)) else x for x in row])

def atten(tau, x):
    """Dust-only depth divided by its i' depth."""
    if np.isscalar(tau) and tau == 0:
        return x
    return np.expm1(-tau*x)/np.expm1(-tau)

def shape(wave, g, beta, tau):
    return g + (1-g)*atten(tau, (I/np.asarray(wave))**beta)

def tau_at(b, x):
    # Solve 1 + ... = b, with 1 <= b <= x and x>1. Numerically 60 is opaque.
    if b <= 1:
        return 60.
    if b >= x:
        return 0.
    return brentq(lambda t: atten(t,x)-b,0.,60.,xtol=1.e-14)

def cap_m(b, cap, p=P, base=I/B):
    x = base**cap
    return atten(tau_at(b,x),x**p)

def envelope(b, m, cap, p=P, base=I/B, one_sided=False):
    """Exact central ceiling or conservative relaxation with b<=b_hi, m>=m_lo.
    None means incompatible, not zero. Grey is a fraction of the i' loss.
    """
    x = base**cap
    y = x**p
    if b < 1 or (not one_sided and b > x):
        return None
    if not one_sided and m < 1 + (b-1)*(y-1)/(x-1) - 1.e-12:
        return None
    if m <= 1:
        return 1.
    # Maximise middle colour for each dust share h. Its B/i ratio cannot exceed x.
    def gap(h):
        if h <= 0:
            return 1-m
        q = min(x,1+(b-1)/h)
        return 1+h*(cap_m(q,cap,p,base)-1)-m
    if gap(1) < -1.e-12:
        return None
    h0 = 0. if one_sided else (b-1)/(x-1)
    if gap(h0) >= -1.e-12:
        return 1-h0
    return 1-brentq(gap,h0,1.,xtol=1.e-13)

def witness(g,b=1.94,m=1.31):
    """Find a single dust component for the chosen grey share."""
    q = (b-g)/(1-g)
    def fn(a):
        return g+(1-g)*cap_m(q,a)-m
    beta = brentq(fn,math.log(q)/math.log(I/B),8.)
    tau = tau_at(q,(I/B)**beta)
    assert np.allclose(shape([B,R,I],g,beta,tau),[b,m,1],atol=1e-10,rtol=0)
    return g,beta,tau

def coverage(w, depth_i):
    g,_,tau=w
    return depth_i*(g + (1-g)/(-math.expm1(-tau))) if g < 1 else depth_i

def upper95(b,m,sb,sm,cap,p=P,delta=0.):
    # Simultaneous lower and upper blue, lower middle. Three one-sided tails.
    z = norm.ppf(1-.05/3)
    u = envelope(b+z*sb+delta,m-z*sm-delta,cap,p,one_sided=True)
    if u is None:
        return None
    v=1-max(0.,b-z*sb-delta-1)/((I/B)**cap-1)
    return min(u,v) if v>=0 else None

def budgets():
    rows=[]
    for case,(b,m,sb,sm) in LCO.items():
        for a in (1.5,2.,2.5,3.,3.5,4.,5.,6.):
            rows.append([case,a,b,m,b**P,cap_m(b,a),envelope(b,m,a),
                         upper95(b,m,sb,sm,a)])
    save("ceilings","reduction beta_cap blue middle thin_max dust_max grey_exact grey_upper95",rows)
    # Differential bias allowances per ratio, and effective wavelengths as point proxies.
    b,m,sb,sm=LCO['original']
    shifts=[]
    for delta in (0.,.02,.05,.10):
        for stretch in (.99,1.,1.01):
            base=I/B
            p=math.log(I/(R*stretch))/math.log(base)
            for g in (0.,.5):
                q=(b-g)/(1-g)
                thin=g+(1-g)*q**p
                top=g+(1-g)*cap_m(q,4,p,base)
                u=upper95(b,m,sb,sm,4,p,delta)
                shifts.append([delta,stretch,g,thin,top,u])
    save("stress","bias_allowance_each middle_lambda_factor assumed_g thin_max_m saturated_max_m upper95_all_g",shifts)
    gm=envelope(b,m,4.)
    models={"dust":witness(0.),"half":witness(.5),"edge":witness(gm),"grey":(1.,0.,1.)}
    rows=[]
    for name,w in models.items():
        g,beta,tau=w
        area=coverage(w,.01)
        assert area<=1
        rows.append([name,g,beta if g<1 else None,tau if g<1 else None,area,
                     *shape([B,R,I,K],*w)])
    save("models","model grey_i beta tau_i footprint_for_1pct_i B_i r_i i_i K_i",rows)
    return models

def compare(models):
    rows=[]
    distances=[]
    for ref in ('published','early','late'):
        if ref=='published':
            mu=np.ones(5)  # published unity, retain rounding
            var=(REF['early'][1]+REF['late'][1])/16
        else:
            mu,v=REF[ref]
            var=v/4
        d=1000*(1-(1-D/1000)/mu)
        for rho,scale in [(0.,1.),(.5,1.),(-.2,1.),(0.,1.5)]:
            corr=rho+(1-rho)*np.eye(5)
            a=SE/mu
            b=(1-D/1000)*np.sqrt(var)/mu**2
            cov=scale**2*corr*(np.outer(a,a)+np.outer(b,b))
            for name,w in models.items():
                k=shape(GTC,*w)
                wk=np.linalg.solve(cov,k)
                amp=wk@d/(wk@k)
                assert 0<amp<1000 and coverage(w,amp/1000)<1
                if name in ("dust","half"):
                    rival="half" if name=="dust" else "dust"
                    other=shape(GTC,*models[rival])
                    # Expected spectral distance to a freely rescaled rival.
                    wother=np.linalg.solve(cov,other)
                    amp2=amp*(wother@k)/(wother@other)
                    dif=amp*k-amp2*other
                    dist=math.sqrt(dif@np.linalg.solve(cov,dif))
                    distances.append([ref,rho,scale,name,rival,amp,amp2,dist])
                resid=d-amp*k
                q=resid@np.linalg.solve(cov,resid)
                rows.append([ref,rho,scale,name,amp,q,chi2.sf(q,4),*resid])
    save("distance","baseline rho error_scale source rival fitted_i_ppt rival_i_ppt mahalanobis",distances)
    save("gtc","baseline rho error_scale model fitted_i_ppt chisq_4df nominal_tail residual556_ppt residual618_ppt residual709_ppt residual792_ppt residual868_ppt",rows)


def forecasts(models):
    # D_K - 0.5 D_i < 0 falsifies half grey even without the beta cap.
    # Assume marginal Gaussian depth errors s, then sigma(T) <= 1.5 s.
    rng=np.random.default_rng(8462852)
    rows=[]
    scenarios={"boundary":.5, "dust":float(shape(K,*models["dust"])),
               "half":float(shape(K,*models["half"]))}
    for s in (.5,1.,2.):
        for rho in (-1.,0.,.5,.9):
            noise_i,noise2=rng.standard_normal((2,N))
            dt=s*((rho-.5)*noise_i+math.sqrt(1-rho**2)*noise2)
            sd=s*math.sqrt(1.25-rho)
            for bias in (0.,-1.):
                for assumption,assumed in (("worst",1.5*s),("matched",sd),("ignore",s*math.sqrt(1.25))):
                    cut=norm.ppf(.05)*assumed
                    for model,r in scenarios.items():
                        mean=10.*(r-.5)+bias
                        p=norm.cdf((cut-mean)/sd)
                        hits=int(np.count_nonzero(dt+mean<cut))
                        assert abs(hits-N*p)<6*math.sqrt(N*p*(1-p))+3
                        rows.append([s,rho,bias,assumption,model,r,p,hits,N])
    save("forecast","error_each_ppt true_rho bias_T_ppt covariance_rule model K_i analytic_rejection rejects n",rows)

def verify(models):
    # Independent nonlinear two-equation solves for the example geometries.
    rows=[]
    for name in ("dust","half"):
        g,beta,tau=models[name]
        def forward(z):
            return (g+(1-g)*(1-np.exp(-z[1]*(I/np.array([B,R]))**z[0]))/
                    (1-math.exp(-z[1]))-np.array([1.94,1.31]))
        fit=least_squares(forward,[2.5,.3],bounds=([.0001,.0001],[6,5]),
                          ftol=1.e-14,xtol=1.e-14,gtol=1.e-14)
        assert np.max(np.abs(fit.x-[beta,tau]))<1.e-8
        rows.append([name+'_equation_error',np.max(np.abs(forward(fit.x)))])
    # A separate discretised optimisation with area <= 100% at D_i=1%.
    gmax=models["edge"][0]
    for n in [32,64,128]:
        a,t=np.meshgrid(np.linspace(.01,4,n),np.geomspace(.001,15,2*n))
        u=-np.expm1(-t)
        colors=[np.r_[1.,(-np.expm1(-t*(I/l)**a)/u).ravel()] for l in (B,R)]
        c=np.zeros(len(colors[0]))
        c[0]=-1
        lp=linprog(c,A_eq=[np.ones(len(c)),*colors],b_eq=[1,1.94,1.31],
                   A_ub=[.01*np.r_[1.,1/u.ravel()]],b_ub=[1],method='highs')
        assert lp.success and -lp.fun<=gmax+1e-7
        rows.append(['lp_'+str(n),-lp.fun])
    assert abs(lp.fun+gmax)<.0001 and abs(models['edge'][1]-4)<1.e-9
    # Direct check with different slopes and optical depths mixed along each ray.
    rng=np.random.default_rng(20170520)
    beta=rng.uniform(0,4,(8192,6,3))
    tau=np.exp(rng.uniform(-7,1,beta.shape))
    area=rng.dirichlet(np.ones(6),len(tau))
    def depth(lam):
        return (-np.expm1(-(tau*(I/lam)**beta).sum(axis=2))*area).sum(axis=1)
    b=depth(B)/depth(I)
    m=depth(R)/depth(I)
    x=(I/B)**4
    assert np.all(m>=1+(b-1)*(x**P-1)/(x-1)-1.e-10)
    assert np.all(m<=[cap_m(r,4)+1.e-10 for r in b])
    rows.append(['mixed_trials_passed',len(tau)])
    save("checks","check value",rows)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks are active")
    models=budgets()
    compare(models)
    forecasts(models)
    verify(models)
    print("Seven CSVs written. All assertions passed.")

