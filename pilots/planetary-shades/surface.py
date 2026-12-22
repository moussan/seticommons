"""Post-plan existence test for a spectrally selective, passive Lambert surface.

No new data. Compute a second-colour prediction for each solution.
"""
import csv
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre
from limits import C2, SB, SUN, save

# Absorptivity = emissivity = 1 below 4 microns and from 12 to 18.
# Elsewhere the surface emits with emissivity eta, reflecting the rest.
def occupation(wave, T):
    return 1/np.expm1(C2/(wave*T))

def planck_mean(T, eta, x, w):
    # Integrate x^3/(exp(x)-1) over the two regions with emissivity eta.
    # Normalization for the integral over the entire blackbody = pi^4/15.
    def part(low,high):
        t=low[:,None]+(high-low)[:,None]*x
        return (high-low)*((t**3/np.expm1(t))@w)
    a=C2/np.atleast_1d(T)
    tail=part(np.zeros_like(a),a/18)+part(a/12,a/4)
    return 1-(1-eta)*tail*(15/np.pi**4)

def test(row, order):
    star=float(row['Teff_K'])
    irr=star/float(row['a_over_R'])**.5
    tb=float(row['Tb_K'])
    x,w=roots_legendre(order)
    mu,w=(x+1)/2,w/2
    def mean(T,eta):return planck_mean(T,eta,mu,w)
    def disk(eta,received):
        # Solve energy balance at every point. Normal incidence at disk centre.
        heat=received*irr**4*mu*mean(star,eta)[0]
        l=np.full(order,2.0)
        h=np.full(order,1500.)
        for _ in range(52):
            t=(l+h)/2
            more=mean(t,eta)*t**4<heat
            l,h=np.where(more,t,l),np.where(more,h,t)
        assert np.max(abs(mean(t,eta)*t**4/heat-1))<1.e-9
        thermal=2*w*mu
        f15=thermal@occupation(14.87,t)
        f10=eta*(thermal@occupation(10,t))
        # Lambert reflection at full phase in the 10 micron window.
        reflected=(1-eta)*(2/3)*received*(irr/star)**4*occupation(10,star)
        return f15,f10,reflected
    target=occupation(14.87,tb)
    # Reference: black surface with incident flux adjusted to fit the same disk.
    fit=brentq(lambda h:disk(1.,h)[0]-target,.1,1.)
    ref=disk(1.,fit)[1]
    result=[]
    for name,f in [('half',.5),('quarter',.25),('earth',SUN/(SB*irr**4))]:
        def residual(eta):return disk(eta,f)[0]-target
        a,b=residual(0.),residual(1.)
        record=dict(planet=row['planet'],supply_case=name,incident_fraction=f,
                    black_reference_supply=fit,eta0_over_target=1+a/target,
                    eta1_over_target=1+b/target,eta='',star_absorptivity='',
                    thermal_10um_vs_reference='',reflected_10um_vs_reference='',
                    total_10um_vs_reference='')
        if a*b<=0:
            eta=brentq(residual,0.,1.)
            f15,f10,reflected=disk(eta,f)
            assert abs(f15/target-1)<1.e-9
            record.update(eta=eta,star_absorptivity=mean(star,eta)[0],
                          thermal_10um_vs_reference=f10/ref,
                          reflected_10um_vs_reference=reflected/ref,
                          total_10um_vs_reference=(f10+reflected)/ref)
        result.append(record)
    return result

if __name__=='__main__':
    from pathlib import Path
    with Path(__file__).with_name('inputs.csv').open() as f:
        inputs=[r for r in csv.DictReader(f) if r['model']=='1']
    records=[]
    for row in inputs:
        low=test(row,48)
        high=test(row,96)
        for l,h in zip(low,high):
            for key in h:
                if isinstance(h[key],str):assert l[key]==h[key]
                else:assert abs(h[key]-l[key])<1.e-6
        records.extend(high)
    save('surface.csv',records)
