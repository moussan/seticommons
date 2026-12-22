"""Additional checks selected after seeing the signed deficit."""
import numpy as np
from scipy.stats import norm
from search import (ERR,E,Y,BLUE,RED,R,REF,save,covariance,filters,
                    profiles,sd,interval,P,N)
import csv

with open('null.csv') as file:
    critical=float(next(csv.DictReader(file))['critical'])
lines=profiles()
c=covariance(0)
a=filters(lines,c,1)
positive=filters(lines,c,1,BLUE,True)[P]
red=filters(lines,c,1,RED)
blue=filters(lines,c,1,BLUE)
z=norm.ppf(.95)
rows=[]
for kind,weight in [('paired',a[P]),('blue_only',positive)]:
    # Triangle inequality for standard deviations, regardless of correlations.
    A=max(weight@Y,0.)
    assert REF>z*(abs(R)@ERR)
    any_cov=(A+z*abs(weight)@ERR)/(REF-z*abs(R)@ERR)
    for label,model in [('primary',c),('AR04',covariance(.4)),('AR07',covariance(.7)),
                         ('errors_x1.5',2.25*c)]:
        rows.append(dict(estimator=kind,uncertainty=label,
                    signed_ratio=weight@Y/REF,upper95=interval(weight,model,z),
                    arbitrary_corr_nominal_errors=any_cov))
save('robustness',rows)

false=[]
for seed,rho in [(18051,.4),(18052,.7)]:
    rng=np.random.default_rng(seed)
    chol=np.linalg.cholesky(covariance(rho))
    count=0
    for _ in range(N//2000):
        sim=rng.standard_normal((2000,80))@chol.T
        scores=sim@a.T/sd(a,c)
        idx=scores.argmax(axis=1)
        count+=int(np.sum((scores.max(axis=1)>critical)&((sim*red[idx]).sum(axis=1)>0)
                         &((sim*blue[idx]).sum(axis=1)>0)))
    false.append(dict(seed=seed,n=N,actual_rho=rho,assumed_rho=0,false_leads=count))
save('misspecification',false)
