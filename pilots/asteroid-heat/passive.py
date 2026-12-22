"""Illustrative dark-slab cooling. No parameter estimation of the asteroid."""
import numpy as np
from scipy.constants import h,c,k,sigma
from scipy.integrate import solve_ivp
from scipy.stats import norm
from extract import read,save
from test_heat import summaries,ROT,Z,FLOOR

def main():
    bands=read()['1.2']
    mean,errors=summaries(bands)
    se=errors['coherent']
    rows=[]
    for initial in [140,160,180]:
        for hours in [.5,1,2]:
            dt=hours*3600
            eps=.9
            for C in [300,1000,3000,10000,30000,100000,300000]:
                end=(initial**(-3)+3*eps*sigma*dt/C)**(-1/3)
                numeric=solve_ivp(lambda t,T:-eps*sigma*T**4/C,(0,dt),[initial],
                                  rtol=1e-10,atol=1e-11)
                assert numeric.success and abs(numeric.y[0,-1]-end)<1e-6
                def ratio(w):
                    q=h*c/(k*w*1e-6)
                    return np.mean(np.expm1(q/initial)/np.expm1(q/end))
                dark=np.array([ratio(w) for w,y,s in bands])
                for area in [.05,.10,.15,.20,.25,.30]:
                    model=1-area+area*dark
                    # Independent bands, each internally coherent. True fade zero.
                    z=(np.log(FLOOR/model)-ROT)/se-Z
                    rows.append(dict(initial_K=initial,hours=hours,C_J_m2_K=C,area=area,
                        end_K=end,short=model[0],middle=model[1],long=model[2],
                        max_abs_z=max(abs(np.log(model/mean)/se)),
                        satisfies_floor=int(min(model)>=FLOOR),
                        prob_no_rejection=np.prod(norm.sf(z))))
    save('passive',rows)
    best=min(rows,key=lambda r:r['max_abs_z'])
    print('illustrative closest grid member',best)
    for r in rows:
        if r['initial_K']==160 and r['hours']==1 and r['area']==.15:
            print(r)

if __name__=='__main__':main()
