"""Power and false positives of a two-channel diagnostic, not a fit to the data."""
from math import hypot, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from scipy.special import ndtr
from measure import flux, wind, save
from balance import D, DD, H, P, QTEST, W, invert, rate

N = 250000
Z = norm.ppf(.95)
SH = (.069+.060)/2
SD = DD/3


def analytic(h,x,bias,k,sh,sd):
    sx = hypot(sd/P,k*sh)
    threshold = Z-h/sh
    # Condition on heat error z, allowing for the same noise in the loss correction.
    def integrand(z):
        return np.exp(-z*z/2)/np.sqrt(2*np.pi)*ndtr((P*(x-k*sh*z-Z*sx)+bias)/sd)
    return quad(integrand,threshold,np.inf,epsabs=1e-13)[0]


def main():
    k,om = flux(),wind()
    rng = np.random.default_rng(122206)
    a,b = rng.normal(size=(2,N))
    rows = []
    for label,bias,sw in [('known',0.,0.),('wind_scatter',0.,.6),
                          ('true_high_assume_low',W-om,0.),('true_low_assume_high',om-W,0.),
                          ('infall_overstated',.5,0.),('infall_understated',-.5,0.)]:
        sd = hypot(SD,sw)
        sx = hypot(sd/P,k*SH)
        for scenario,x,s,n in [('reference',0.,0.,0.),('storage',0.,.15,0.),
                               ('natural_offset',0.,0.,.15),('export',.15,0.,0.),
                               ('split',.075,.075,0.)]:
            heat = 1+x+s+n
            obs = heat+SH*a
            measured = rate(heat,x,om,.5,k)+bias+sd*b
            est = invert(measured,obs,om,.5,k)
            heat_gate = obs>1+Z*SH
            loss_gate = est>Z*sx
            flag = heat_gate & loss_gate
            expected = analytic(heat-1,x,bias,k,SH,sd)
            mc = flag.mean()
            assert abs(mc-expected)<6*sqrt(expected*(1-expected)/N)+2/N
            rows.append([label,scenario,N,bias,heat_gate.sum(),loss_gate.sum(),flag.sum(),
                         mc,expected,sqrt(mc*(1-mc)/N)])
    save('trials','calibration truth n rate_bias heat_flags loss_flags both_flags '
         'fraction analytic mc_se',rows)
    rows = []
    for x in [0.,.025,.05,.075,.10,.125,.15,.175,.20,.225,.25,.30]:
        rows.append([x,analytic(x,x,0,k,SH,SD),analytic(x,x,0,k,SH,hypot(SD,.6)),
                     analytic(x,x,0,k,SH/2,SD/2),analytic(x,0,0,k,SH,SD)])
    save('power','export known_wind wind_scatter half_errors stored_same_total',rows)
    print('Heat and export thresholds',Z*SH,Z*hypot(SD/P,k*SH))
    print('Observed heat excess',H-1)
    print('Matched 15% loss-only power',ndtr(P*QTEST/SD-Z))
    print('Maximum combined rate sigma for 80% loss-only power',P*QTEST/(Z+norm.ppf(.8)))
    print('Export increase needed to cancel wind shift',(W-om)/P)


if __name__=='__main__':
    main()
