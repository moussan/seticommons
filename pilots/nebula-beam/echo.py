"""Illustrative departures from steady state after switching illumination."""
from scipy.integrate import solve_ivp
import numpy as np
from inputs import coefficients,observations,energies,save
from budget import Z

def run():
    H,Y=energies()
    (R,err),_,_=observations()
    t,_,a=coefficients('he_ii','4_3',100)
    alpha=np.exp(np.interp(np.log(13500),np.log(t),np.log(a)))
    final=.1/.8*Y/H
    rows=[]
    for ne in [1,10,50]:
        tau=1/(ne*alpha*365.25*86400)
        for start in [.5,.6,.8,1.]:
            for goal in [R,R-Z*err]:
                # Fixed electron density, temperature and hydrogen emission.
                age=tau*np.log((start-final)/(goal-final))
                sol=solve_ivp(lambda time,r:(final-r)/tau,(0,age),[start],rtol=1e-10,atol=1e-12)
                assert sol.success and abs(sol.y[0,-1]-goal)<1e-9
                rows.append(dict(ne_cm3=ne,tau_years=tau,initial_ratio=start,steady_ratio=final,
                    target_ratio=goal,years_after_switch=age,excess_fraction=(goal-final)/goal))
    save('echo',rows)

if __name__=='__main__':run()
