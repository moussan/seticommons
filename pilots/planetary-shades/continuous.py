"""Independent solution at one wavelength via a smooth stationarity condition."""
import math,csv
from scipy.optimize import brentq
from scipy.integrate import quad

K=6.62607015e-34*299792458/1.380649e-23/14.87e-6
x0=brentq(lambda x:4*(1-math.exp(-x))-x,3,4)
def light(x):return 1/math.expm1(x)
# Energy cost per unit intensity at the optimum of u I - E, in natural units.
# E=x^-4, I=1/(exp(x)-1), x=hc/(lambda k T).
def u(x):return 16*math.sinh(.5*x)**2/x**5
def jac(x):return u(x)*(5/x-1/math.tanh(.5*x))
def disk(xc):
    # u(x)=u(xc)*mu where mu is the cosine of the viewing angle.
    # The dark limb mu < u(x0)/u(xc) contributes zero.
    area=quad(lambda x:2*u(x)*light(x)*jac(x),xc,x0,epsabs=1e-12)[0]/u(xc)**2
    return area
def optimum(tb,irr):
    xc=brentq(lambda x:disk(x)-light(K/tb),.7,x0)
    ratio=2*(K/irr)**4*quad(lambda x:jac(x)/x**4,xc,x0,epsabs=1e-12)[0]/u(xc)
    return ratio,K/xc,u(x0)/u(xc)
if __name__=='__main__':
    with open('limits.csv') as f: rows=list(csv.DictReader(f))
    with open('continuous.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['planet','model','stress','required_fraction','max_diverted','center_K','dark_below_mu'])
        for r in rows:
            if r['spectrum']!='mono':continue
            a,t,mu=optimum(float(r['Tb_K']),float(r['Tirr_K']))
            assert float(r['min_power_fraction'])-1.e-8<=a<=float(r['feasible_fraction'])+1.e-8
            w.writerow([r['planet'],r['model'],r['stress'],f'{a:.8f}',f'{1-a:.8f}',f'{t:.4f}',f'{mu:.6f}'])
    print('Continuous monochromatic optima lie in all 18 grid brackets.')
