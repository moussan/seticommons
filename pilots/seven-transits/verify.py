"""Offline checks on published aggregates and controls. Run with assertions enabled."""
import numpy as np, json, csv
from pathlib import Path
from analyze import WORD,project,read
assert np.allclose([np.dot(WORD,np.roll(WORD,k)) for k in range(7)],[6,-1,-1,-1,-1,-1,-1])
assert np.allclose(abs(np.fft.fft(WORD))**2,[0,7,7,7,7,7,7])
# Verify drift rejection and that dropping a slot never renumbers the others.
n=np.array([0.,1,3,4,6])+28
y=np.array([WORD[(int(i)+3)%7] for i in n])*2.75+23-.6*n
a=project(np.array([n,y,[2,4,.5,1,3]]).T)
assert np.allclose(a[:,0],2.75*a[:,4])
obs=read('observed.csv')
cov=read('coverage.csv')
assert len(cov)==144 and len(obs)==len({r['kic'] for r in obs})==72
assert {r['koi'] for r in cov if r['match']=='True'}=={'144.01','179.01','179.02'}
assert {r['koi'] for r in cov if r['status']=='selected'}=={r['koi'] for r in obs}
assert [r['koi'] for r in obs if r['match']=='True']==['144.01']
assert sum(int(r['cycles']) for r in obs)==2487
assert sum(int(r['used_events']) for r in obs)==15359
assert sum(float(r['delta_chi2'])>0 for r in obs)==19
assert sum(float(r['delta_chi2'])>max(0,float(r['best_sine'])) for r in obs)==7
for r in obs:
    assert float(r['p'])==(int(r['ge'])+1)/20000
    assert float(r['p'])*72>.05
    assert r['timing_pass']==r['lead']=='False'
    assert float(r['koi'])<200
assert max(obs,key=lambda r:float(r['delta_chi2']))['koi']=='128.01'
assert abs(float(next(r for r in obs if r['koi']=='144.01')['delta_chi2'])+4.61975446)<1.e-7
inj=read('injections.csv')
assert [int(r['exact']) for r in inj if r['group']=='density_match']==[0,14,14]
assert [int(r['exact']) for r in inj if r['group']=='all']==[366,774,878]
print('Code, drift, coverage, score and recovery checks passed.')
