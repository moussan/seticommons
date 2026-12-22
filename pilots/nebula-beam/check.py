"""Verify photon counts independently, solve the budget, test decision errors."""
import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm
from inputs import observations,energies,save,coefficients
from budget import BETA,HE,Z,EV

def check():
    (R,sig),metals,zones=observations()
    H,Y=energies()
    # Independent direct interpolation of the energy per event on the common grid.
    def interp(atom,line):
        t,j,a=coefficients(atom,line)
        i=list(t).index(12500)
        assert t[i+1]==15000
        w=np.log(13500/12500)/np.log(15000/12500)
        return (j[i]/a[i])**(1-w)*(j[i+1]/a[i+1])**w
    # Line photon ratio times yield ratio must recover the energy calculation.
    count=R*(4686/4861)*(interp('h_i','4_2')/BETA)/(interp('he_ii','4_3')/HE)
    assert abs(count-R*H/Y)<1e-12
    assert np.isclose(energies(10000)[0]/BETA,.117,atol=.001)
    floor=13.6+metals[:,0].sum()*H/EV
    out=[]
    for s in [1,.8,.5,.25]:
        for eff in [1,.75,.5]:
            for r in [.01,.05,.10,.15,.20,.25]:
                # Per net H recombination, maximize supported helium events.
                # s*soft <= 1, hard <= r*soft, combined incident energy >= floor.
                res=linprog([0,-eff],A_ub=[[s,0],[-r,1],[-15,-100]],
                            b_ub=[1,0,-floor],bounds=(0,None))
                assert res.success==((15+100*r)/s>=floor)
                if res.success:assert abs(-res.fun-eff*r/s)<1e-10
                out.append(dict(soft_eff=s,hard_eff=eff,mix=r,energy_feasible=int(res.success),
                    max_He_per_H=-res.fun if res.success else '',required=count,
                    passes_both=int(res.success and -res.fun>=count)))
    save('optimization',out)
    print('He/H from photon counts',count)

def simulate():
    (R,sig),_,_=observations()
    H,Y=energies()
    K=H/Y
    low=BETA/12.2/energies(10000)[1]
    n=200000
    rng=np.random.default_rng(2497)
    z=rng.standard_normal(n)
    g=rng.standard_normal(n)
    rows=[]
    for atom,actual in [('standard',K),('paper',BETA/12.2/Y),('cold_paper',low)]:
        for r in [.08,.1,.11,.12,.125,.15,.20]:
            mu=r/(.8*actual)
            for gain in [0,.05,.10]:
                obs=mu*(1+gain*g)+sig*z
                for rule,k in [('standard',K),('wide',low)]:
                    cutoff=.1/(.8*k)+Z*sig
                    rejected=int(np.sum(obs>cutoff))
                    pred=norm.sf((cutoff-mu)/np.hypot(sig,gain*mu))
                    err=np.sqrt(pred*(1-pred)/n)
                    assert abs(rejected/n-pred)<6*err+5/n
                    rows.append(dict(true_atomic_model=atom,hard_per_soft=r,true_ratio=mu,
                        gain_sd=gain,rule=rule,cutoff=cutoff,trials=n,rejected=rejected,
                        rejection_rate=rejected/n,analytic=pred,mc_se=err))
    save('power',rows)
    print('95 percent power at',.1+2*Z*sig*.8*K,'standard')
    print('Observed ratio, standard and wide cutoffs',R,.1/(.8*K)+Z*sig,.1/(.8*low)+Z*sig)

if __name__=='__main__':
    check()
    simulate()
