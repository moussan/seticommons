"""One-sided limits on preservation of brightness during a pure shadow."""
import numpy as np
from scipy.stats import norm
from extract import read,save,BANDS

Z=norm.isf(.05/3)
FLOOR=.98
# Optional double-peaked sinusoid in magnitudes, Mueller et al. sec 2 and Table 3.
ROT=.4*np.log(10)*.070*abs(np.sin(2*np.pi*(4+7/60)/103.02))
MODELS=('independent','gain','coherent')
def summaries(bands):
    means=np.array([np.mean(y) for w,y,s in bands])
    se=[]
    for w,y,s in bands:
        sy=2*(.03*y)**2
        assert np.all(s*s>=sy)
        # Coherent 3% per visit plus independent residuals. Full coherence
        # instead adds all displayed channel uncertainties linearly.
        se.append([np.linalg.norm(s)/y.sum(),
                   np.sqrt(2*.03**2+(s*s-sy).sum()/y.sum()**2),s.sum()/y.sum()])
    return means,dict(zip(MODELS,np.array(se).T))

def limits(data):
    rows=[]
    for obs,bands in data.items():
        mean,errors=summaries(bands)
        for model,se in errors.items():
            for j,((lo,hi),(w,y,s)) in enumerate(zip(BANDS,bands)):
                upper=mean[j]*np.exp(Z*se[j])
                rows.append(dict(visit=obs,low_um=lo,high_um=hi,n=len(y),model=model,
                   mean=mean[j],median=np.median(y),drop_pct=100*(1-mean[j]),
                   log_se=se[j],upper=upper,excludes_98=int(upper<FLOOR),
                   upper_rotation=upper*np.exp(ROT) if obs=='1.2' else '',
                   max_fading_pct=100*max(0,1-upper/FLOOR),
                   min_variable_pct=100*max(0,1-upper)))
    save('bands',rows)
    y,se=summaries(data['1.2'])
    save('drift',[dict(model=model,log_fade=d,baseline_ratio=np.exp(-d),
        joint_ceiling=np.min(y*np.exp(Z*s+d)),
        excludes_98=int(np.min(y*np.exp(Z*s+d))<FLOOR))
        for model,s in se.items() for d in [0,.005,.01,ROT,.02,.03,.05]])

def simulate(bands):
    mean,errors=summaries(bands)
    n=200000
    rng=np.random.default_rng(6172006)
    a=rng.normal(size=(n,3))
    common=rng.normal(size=(n,1))
    rows=[]
    for truth,noise in [
        ('independent',a*errors['independent']),
        ('gain',common*np.sqrt(2)*.03+a*np.sqrt(errors['gain']**2-2*.03**2)),
        ('coherent_by_band',a*errors['coherent']),
        ('coherent_all',common*errors['coherent'])]:
        for rule in ['independent','gain','coherent','coherent_rotation']:
            drift=ROT if rule=='coherent_rotation' else 0
            se=errors['coherent' if drift else rule]
            edge=np.min(noise+Z*se+drift,axis=1)
            for ratio in [.98,.95,.90,.85,.80]:
                for fade in [0,ROT]:
                    hits=int(np.sum(edge+np.log(ratio)-fade<np.log(FLOOR)))
                    rows.append(dict(noise=truth,rule=rule,intrinsic_ratio=ratio,log_fade=fade,
                        n=n,excluded=hits,rate=hits/n,mc_se=np.sqrt(hits*(n-hits)/n**3)))
    save('trials',rows)

if __name__=='__main__':
    data=read()
    print('critical z, rotation log allowance',Z,ROT)
    limits(data)
    simulate(data['1.2'])
