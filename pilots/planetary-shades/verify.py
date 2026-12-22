"""Offline checks of all saved decisions and a separate energy-balance calculation."""
import csv
from pathlib import Path
from math import exp, isclose, pi, expm1, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq

def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

def key(row):
    return row['planet'],row['model'],row['stress']

fine=read('limits')
coarse=read('coarse')
assert len(fine)==len(coarse)==36
assert len({key(r)+(r['spectrum'],) for r in fine})==36
optima={key(r):float(r['required_fraction']) for r in read('continuous')}
assert len(optima)==18
for r,c in zip(fine,coarse):
    assert key(r)==key(c) and r['spectrum']==c['spectrum']
    lower=float(r['min_power_fraction'])
    upper=float(r['feasible_fraction'])
    assert 0<=upper-lower<.000436 and float(c['min_power_fraction'])<=lower<=upper<=float(c['feasible_fraction'])
    assert upper<float(r['uniform_disk_fraction'])
    if r['spectrum']=='mono':assert lower-1e-8<=optima[key(r)]<=upper+1e-8
    for name,cap in [('half',.5),('three_quarters',.25),('earth',1361/float(r['stellar_Wm2']))]:
        # No decision cuts through a numerical bracket.
        assert (lower>cap)==bool(int(r[name+'_excluded']))==(upper>cap)
        if r['planet']=='b' and name!='half':assert lower>cap
    assert (float(r['brightness_factor_half'])>1)==(lower>.5)
    assert abs(1-lower-float(r['shade_ceiling']))<1e-8

ctrl=read('controls')
noise=read('noise')
assert len(noise)==len(ctrl)==8
for row,n in zip(ctrl,noise):
    assert row['planet']==n['planet']
    assert float(row['minimum_fraction'])<=float(n['absorbed'])
    assert row['albedo_without_shade']==row['shade_at_zero_albedo']
    if n['absorbed']=='0.5':
        assert .38<float(n['probability_reject_half_central'])<.40
        assert .010<float(n['probability_reject_half_T_minus_2_errors'])<.012
assert len(read('selective'))==6
assert all(.02<float(r['min_fraction'])<.042 for r in read('selective'))

# Independent scalar integration. Integrate the bright windows directly,
# using a series in exp(-x) for the tail rather than the gray complement.
K=6.62607015e-34*299792458/1.380649e-23*1.e6
def tail(x):
    return sum(exp(-n*x)*(x**3/n+3*x**2/n**2+6*x/n**3+6/n**4)
               for n in range(1,151))*15/pi**4

def mean(t,eta):
    a=K/t
    return eta+(1-eta)*(tail(a/4)+tail(a/18)-tail(a/12))

def check_equilibrium(mu,star,axis,eta,incident):
    heating=mu*incident*star**4/axis**2*mean(star,eta)
    return brentq(lambda t:t**4*mean(t,eta)-heating,1.,1500.)

with Path(__file__).with_name("inputs.csv").open() as file:
    inputs={r["planet"]:r for r in csv.DictReader(file) if r["model"]=="1"}
surfaces=read('surface')
assert len(surfaces)==6
for row in surfaces:
    point=inputs[row['planet']]
    star,axis,temp=map(float,(point['Teff_K'],point['a_over_R'],point['Tb_K']))
    eta,inc,ref=map(float,(row['eta'],row['incident_fraction'],row['black_reference_supply']))
    assert 0<eta<1 and abs(mean(star,eta)-float(row['star_absorptivity']))<1.e-8
    def intensity(wave,T):return 1/expm1(K/(T*wave))
    def full(wave):
        def ring(mu):
            t=check_equilibrium(mu,star,axis,eta,inc)
            return 2*mu*intensity(wave,t)
        return quad(ring,0,1,epsabs=1.e-9)[0]
    def black(wave):
        return quad(lambda mu:2*mu*intensity(wave,star/sqrt(axis)*(mu*ref)**.25),0,1)[0]
    for value in full(14.87),black(14.87):
        assert isclose(value,intensity(14.87,temp),rel_tol=1.e-6)
    refl=2/3*inc*(1-eta)*intensity(10,star)/axis**2
    assert abs((eta*full(10)+refl)/black(10)-float(row['total_10um_vs_reference']))<1.e-6
print('Verified 36 exclusion tests, 18 smooth solutions, 8 controls and 6 selective surface models.')
