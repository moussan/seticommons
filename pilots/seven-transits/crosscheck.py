"""Second calculation with pandas, a direct least squares projection and a distinct RNG."""
from pathlib import Path
import pandas as pd, numpy as np
g=pd.read_csv('geometry.csv')
g['KOI']=g.kepoi_name.str[1:].astype(float)
t=pd.read_csv('timing.tsv',sep='\t')
assert g.KOI.is_unique
g=g[g.koi_disposition.isin(['CONFIRMED','CANDIDATE']) & g.koi_fittype.isin(['LS','MCMC','LS+MCMC'])]
g=g[(g.koi_smass>0)&(g.koi_srad>0)&(g.koi_srho>0)&(g.koi_duration>0)&(g.koi_duration<2.4*g.koi_period)&g.koi_impact.between(0,.8)&(g.koi_ror>0)&(g.koi_ror<.15)].copy()
g['multiplicity']=1.408*g.koi_smass/g.koi_srad**3/g.koi_srho
g['hit']=g.multiplicity.between(7/1.5,7*1.5)
print('valid geometry, valid stars, hits',len(g),g.kepid.nunique(),g.hit.sum())
print(g[g.hit].to_string(index=False))
print('timing intersection',g.KOI.isin(t.KOI).sum(),g[g.hit].KOI.isin(t.KOI).sum())
t=t[(~t.duplicated(['KOI','N'],keep=False))&(t['f_O-C'].str.strip()=='')&(t['Over']==0)&(t['Out']==0)&np.isfinite(t['O-C'])&(t['e_O-C']>0)&np.isfinite(t['e_O-C'])].copy()
t['block']=t.N//7
print('valid timing',len(t),t.KOI.nunique())
d=t.merge(g,on='KOI')
print('good overlap timing',len(d),d.KOI.nunique())
pp=d.groupby('KOI').apply(lambda f: np.polyfit(f.N,f.tn,1)[0]/f.koi_period.mean(), include_groups=False)
print('bad periods',pp[(pp-1).abs()>.001])
d=d[d.KOI.isin(pp[(pp-1).abs()<=.001].index)]
blocks=d[d.groupby(['KOI','block']).N.transform('count')>=5]
f=blocks[blocks.groupby('KOI').block.transform('nunique')>=8]
print('eligible',f.KOI.nunique(),f.kepid.nunique(),f[f.hit].KOI.unique())
hosts=g[g.KOI.isin(f.KOI)].sort_values(['hit','KOI'],ascending=[False,True]).drop_duplicates(subset='kepid')
d=f[f.KOI.isin(hosts.KOI)]
print('before testing',d.kepid.nunique(),len(d),d.groupby('KOI').block.nunique().sum())
word=np.array([0,1,1,-1,1,-1,-1.])
def fitgroup(gr):
 n=gr['N'].values;y=gr['O-C'].values;w=1/gr['e_O-C'].values
 X=np.array([np.ones(len(gr)),n%7]).T*w[:,None]
 h=np.arange(1,4)*2*np.pi/7
 z=(n%7)[:,None]*h
 templates=np.hstack([word[(n[:,None]+np.arange(7))%7],np.sin(z),np.cos(z)])
 Y=np.c_[y,templates]*w[:,None]
 return Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]
def score(koid,g):
 b=[fitgroup(z) for k,z in g.groupby('block',sort=True)]
 half=len(b)//2
 early=np.vstack(b[:half])
 late=np.vstack(b[half:])
 X=early[:,1:8];y=early[:,0]
 A=y@X/(X*X).sum(axis=0)
 k=np.argmax(A*(y@X))
 z=late[:,0]; yh=late[:,1+k]*A[k]
 score=z@z-(z-yh)@(z-yh)
 ss=[]
 for i in range(3):
  ii=[8+i,11+i]
  bs=np.linalg.lstsq(early[:,ii],y,rcond=None)[0]
  zz=z-late[:,ii]@bs
  ss.append(z@z-zz@zz)
 rng=np.random.default_rng(240+int(koid*100))
 scores=np.zeros(19999)
 orig=0.
 for bk in b[half:]:
  zz=bk[:,0]; err=zz[:,None]-bk[:,1:8]*A[k]
  delta=zz@zz-(err**2).sum(axis=0)
  orig+=delta[k]
  scores+=rng.choice(delta,size=len(scores))
 p=(1+(scores>=orig-1e-10).sum())/(len(scores)+1)
 return dict(KOI=koid,KIC=g.kepid.iloc[0],mult=g.multiplicity.iloc[0],events=len(g),B=len(b),A=A[k],phase=k,score=score,sinbest=max(ss),p=p)
r=pd.DataFrame([score(k,o) for k,o in d.groupby('KOI')])

published=pd.read_csv(Path(__file__).with_name('observed.csv'))
compare=published.merge(r,left_on='koi',right_on='KOI',validate='1:1',suffixes=('_official','_other'))
assert len(compare)==len(published)==len(r)==72
for x,y in [('phase_official','phase_other'),('cycles','B'),('used_events','events'),
            ('delta_chi2','score'),('best_sine','sinbest'),('amplitude_min','A'),('density_ratio','mult')]:
    assert np.allclose(compare[x],compare[y],rtol=0,atol=1e-9)
assert (r.p*len(r)>.05).all()
print('All 72 selections and deterministic predictions match. Independent randomizations give no leads.')
