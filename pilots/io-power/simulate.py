"""Calibration stress tests. Only synthetic UV powers enter the test below."""
from statistics import NormalDist
from math import log,sqrt
import numpy as np
from budget import x,l,p,D,write
from extract import updated

N=100000
rng=np.random.default_rng(220126)
z=rng.standard_normal(N)
b=np.exp(.05*rng.standard_normal(N))
rows=[]
for name,L,P in [('2010',l,p),('2013_VIP4',*updated())]:
    src=np.interp(x,L,P,period=360)
    # Extremal ratio for a constant load occurs at an endpoint in 1/P.
    ends = np.array([src.min(),src.max()])
    for true_load in (0,D):
        for eff in (.05,.10,.15):
            uv=(ends-true_load)*eff
            need=(D+uv/.20)/ends
            assert abs(max(need)-max((D+(src-true_load)*eff/.20)/src))<1e-10
            for scatter in (.05,.10,.20):
                assumed=np.exp(scatter*z)
                fails=sum(assumed<max(need))
                rate=fails/N
                analytic=NormalDist().cdf(log(max(need))/scatter)
                assert abs(rate-analytic)<6*sqrt(analytic*(1-analytic)/N)+5/N
                both=(assumed<((D+b[:,None]*uv/.20)/ends).max(axis=1)).mean()
                rows.append([name,true_load,eff,scatter,N,fails,rate,analytic,float(both)])
write('trials','model true_load_GW true_effective_yield supply_log_sigma N '
      'fixed_rejections rejection_rate analytical_rate rate_with_UV_log_sigma_0.05',rows)
