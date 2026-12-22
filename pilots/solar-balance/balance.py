"""Solar power and effective mass rates. Units are defined in METHODS.md."""
import numpy as np
from measure import save, flux, wind

# Pitjeva et al. 2201.09804, sections 3-5. Positive G means increasing G.
# All dynamical rates in units of 10^-14 per year.
P, DP = 6.760, .041
D, DD = 10.2, 1.4
W, DW = 4.8, 1.8
ACC = 1.0
# Gonzalez-Garcia et al. 2311.16226, Eq. 3.8 without luminosity constraint.
H, HLO, HHI = 1.038, 1.038-.15, 1.038+.17
QTEST = .15


def rate(heat,export,w,a,k,p=P,g=0.):
    return p*(1+k*heat+export)+w-a-g


def invert(d,heat,w,a,k,p=P,g=0.):
    return (d-w+a+g)/p-1-k*heat


def main():
    k = flux()
    om = wind()
    models = {'OMNI_fixed':(om,om),'Ulysses_fixed':(W,W),
              'OMNI_stress':(.70*om,1.30*om),'Ulysses_range':(W-DW,W+DW)}
    # A signed residual is diagnostic. Do not interpret negative power literally.
    rows = []
    for label,w in [('OMNI',om),('Ulysses',W)]:
        for acc in [0,.5,1]:
            x = invert(D,H,w,acc,k)
            rows.append([label,w,acc,x,H-1-x,rate(1,0,w,acc,k),
                         rate(1.15,0,w,acc,k),rate(1.15,.15,w,acc,k)])
    save('residuals','wind rate accretion signed_export signed_storage '
         'D_reference D_storage15 D_export15',rows)
    # Separate interval checks. The photon and ephemeris endpoints are 3-sigma.
    cases = []
    for wind_id,(lo,hi) in models.items():
        for kind,x,s in [('reference',0.,0.),('stored15',0.,QTEST),
                         ('export15',QTEST,0.),('export25',.25,0.)]:
            heat = 1+x+s
            mn = rate(heat,x,lo,ACC,k,P-DP)
            mx = rate(heat,x,hi,0.,k,P+DP)
            e_ok = (mn<=D+DD and mx>=D-DD)
            h_ok = HLO<=heat<=HHI
            cases.append([wind_id,kind,heat,mn,mx,int(h_ok),int(e_ok),int(h_ok and e_ok)])
    save('cases','wind scenario H_required min_D max_D heat_pass orbit_pass both_pass', cases)

    # For fixed total diversion q, H is determined. Eliminate each nuisance by
    # monotonicity. Intersect the resulting interval with 0 <= x <= q.
    feasible = []
    for label,(lo,hi) in models.items():
        for natural,g in [(0.,0.),(-.05,0.),(.05,0.),(0.,-1.),(0.,1.)]:
            for i in range(301):
                q = i/1000
                heat = 1+q+natural
                if heat<HLO or heat>HHI:
                    continue
                xmin = max(0.,invert(D-DD,heat,hi,0,k,P+DP,g))
                xmax = min(q,invert(D+DD,heat,lo,ACC,k,P-DP,g))
                if xmin<=xmax:
                    feasible.append([label,natural,g,q,xmin,xmax])
    summary = []
    for label in models:
        for n,g in [(0.,0.),(-.05,0.),(.05,0.),(0.,-1.),(0.,1.)]:
            subset = [r[3:] for r in feasible if r[:3]==[label,n,g]]
            ag = [r for r in subset if r[0]==QTEST]
            summary.append([label,n,g,len(subset),max((r[0] for r in subset),default='none'),
                            max((r[2] for r in subset),default='none'),
                            *(ag[0][1:] if ag else ['none','none'])])
    save('profile','wind natural G_rate feasible_q_count max_q max_x min_x_at_15 max_x_at_15',summary)

    pivot = []
    for s,x in [(0.,0.),(.15,0.),(0.,.15)]:
        h=1+x+s
        required = D-P*(1+k*h+x)
        pivot.append([s,x,required,required+ACC,required-om,required-W])
    save('wind_needed','storage export wind_zero_infall wind_max_infall '
         'offset_from_OMNI_no_infall offset_from_Ulysses_no_infall',pivot)
    print('Wind-model shift in signed export',(W-om)/P)
    print('Signal size in mass-rate units',P*QTEST)
    print('Photon rate direct check',3.828e26*31557600/(299792458**2*1.99e30)*1e14)


if __name__=='__main__':
    main()
