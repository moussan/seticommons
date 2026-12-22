"""False-decision checks on artificial data. No random draws or catalog refits."""
import math, numpy as np
from scipy.special import ndtr
from limits import hulls,scenarios,save,UNIT,C2,HERE
from continuous import optimum

S,lo,hi=hulls('mono',.0625)
def brightness(flux):
    k=C2/14.87
    return k/math.log1p(math.expm1(k/UNIT)/flux)

def controls(irr,heat):
    # A local blackbody, with no horizontal heat flow. Energy cost = heat*unshaded.
    mu,w=np.polynomial.legendre.leggauss(96)
    mu=(mu+1)/2
    tb=brightness(float(np.dot(w*mu,S(irr*(heat*mu)**.25))))
    ratio,_,_=optimum(tb,irr)
    assert ratio<=heat+1e-8
    return tb,ratio

if __name__=='__main__':
    ordinary=[]; check=[]
    import csv
    with (HERE/"inputs.csv").open() as file:
        errors={r["planet"]:float(r["Tb_error_K"]) for r in csv.DictReader(file) if r["model"]=="1"}
    for name,m,n,tb,irr in scenarios():
        if n or m!=1:continue
        error=int(errors[name])
        for h in (1.,.75,.5,.25):
            t,r=controls(irr,h)
            ordinary.append(dict(planet=name,albedo_without_shade=1-h,shade_at_zero_albedo=1-h,
                brightness_K=t,minimum_fraction=r,compatible_with_half=int(r<=.5)))
        # Conditional illustration with all uncertainty placed on brightness.
        # The largest permitted flux at half supply comes from the relaxed hull.
        budget=.5*(irr/UNIT)**4
        L,f,e=lo.solve(budget,1)
        threshold=brightness(f+(budget-e)/L)
        for actual in (1.,.75,.5,.25):
            t,r=controls(irr,actual)
            check.append(dict(planet=name,absorbed=actual,true_brightness_K=t,
                    threshold_K=threshold,noise_K=error,
                    probability_reject_half_central=ndtr((t-threshold)/error),
                    probability_reject_half_T_minus_2_errors=ndtr((t-threshold)/error-2)))
        print(name,'half power test threshold',threshold)
    save('controls.csv',ordinary);save('noise.csv',check)
