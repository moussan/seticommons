"""Post-plan response-only lower bound. Assumes a blackbody-equivalent band count."""
import numpy as np
from limits import band,scenarios,SB,save
wave,w=band()
# Reverse the photon integration weights to recover the tabulated throughput.
widths=np.gradient(wave)
widths[[0,-1]]*=.5
throughput=w*wave**4/widths
lam=wave*1e-6
h,c,k=6.62607015e-34,299792458,1.380649e-23
rows=[]
for planet,m,n,tb,irr in scenarios():
    if m!=1:continue
    spectral=2*h*c**2/lam**5/np.expm1(h*c/(lam*k*tb))
    # Divide the observed count by the most efficient photon throughput per joule.
    floor=np.pi*np.trapezoid(spectral*lam*throughput,lam)/np.max(lam*throughput)
    rows.append(dict(planet=planet,stress=n,flux_floor_Wm2=floor,
                     min_fraction=floor/(SB*irr**4),shade_ceiling=1-floor/(SB*irr**4)))
save('selective.csv',rows)
