"""Two separate necessary conditions for a steady two-energy ionizing beam."""
import numpy as np
from scipy.constants import e,h,c
from scipy.stats import norm
from inputs import observations,energies,save

EV=e*1e7  # erg
BETA=h*c/(4861e-10)*1e7
HE=h*c/(4686e-10)*1e7
L=1.4e41
Z=norm.isf(.05)

def run():
    (R,sig),metals,zones=observations()
    H,Y=energies()
    K=H/Y
    # An assumed conversion yield only for the hydrogen line in one stress test.
    models=[('reference',13500,100,'log'),('lowT',12200,100,'log'),
            ('highT',14800,100,'log'),('cold',10000,100,'log'),('hot',20000,100,'log'),
            ('dense',13500,1000,'log'),('linear',13500,100,'linear'),
            ('paper_Hbeta',13500,100,'log')]
    rows=[]
    for name,t,n,mode in models:
        a,b=energies(t,n,mode)
        if name=='paper_Hbeta':a=BETA/12.2
        q=R*a/b
        lo=(R-Z*sig)*a/b
        rows.append(dict(model=name,T_K=t,density_proxy=n,Hbeta_yield=a/BETA,
            He4686_yield=b/HE,He_per_H=q,one_sided_lower=lo,
            r_min_s80_low=.8*lo,max_soft_eff=.1/q,
            energy_floor_eV=13.6+metals[:,0].sum()*a/EV,
            H_rate_s=L/a,He_rate_s=R*L/b,min_power_fixed_mix_erg_s=250*EV*R*L/b,
            max_power_s80_erg_s=25*EV*L/a/.8))
    save('bounds',rows)
    save('zones',[dict(zone=i+1,He_per_H=r*K,hard_per_100_soft_s80=80*r*K,
        max_soft_eff=.1/(r*K)) for i,r in enumerate(zones)])
    # Include the most favorable simultaneous line and atom assumptions.
    alt=BETA/12.2
    rows=[]
    for name,k in [('reference',K),('paper_Hbeta',alt/Y),('cold_paper',alt/energies(10000)[1]),
                   ('split_T',energies(20000)[0]/energies(10000)[1])]:
        for ratio in [R,R-Z*sig,R-3*sig]:
            for soft in [1.,.8,.5,.25]:
                for hard in [1.,.75,.5]:
                    for background in [0.,.25,.5]:
                        r=(1-background)*ratio*k*soft/hard
                        rows.append(dict(model=name,ratio=ratio,soft_H_eff=soft,hard_He_eff=hard,
                            unrelated_He=background,needed_hard_per_soft=r,
                            min_unrelated_He=max(0,1-.1*hard/(ratio*k*soft)),
                            fails_budget=int(r>.1)))
    save('stress',rows)
    floor=13.6+metals[:,0].sum()*H/EV
    rows=[]
    for r in [0,.01,.025,.04,.05,.10,.15,.20,.25,.30]:
        for soft in [1.,.8,.5]:
            cap=(15+100*r)/soft
            rows.append(dict(hard_per_soft=r,soft_H_eff=soft,max_eV_per_H=cap,
                observed_floor_eV=floor,passes_energy=int(cap>=floor),
                maximum_He_per_H=r/soft,required_He_per_H=K*R,
                passes_photon_count=int(r/soft>=K*R)))
    save('energy',rows)
    print('line sum',metals[:,0].sum(),'energy',floor,'K',K,'min s=.8',.8*K*R)
    print('min unrelated He',1-.1/(R*K*.8),'soft threshold at measured ratio',.1/(R*K))

if __name__=='__main__':run()
