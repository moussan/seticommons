"""Translate allowable fractions into continuous loads with periodic storage."""
import numpy as np
from budget import H,D,F,x,u,p,l,sectors,storage,write
from extract import updated


def simulated_minimum(available):
    # Bisection on capacity. Begin full, solve for cyclic feasibility with spill.
    if np.mean(available)<D-1e-7:
        return None
    def works(capacity):
        level=capacity
        for i in range(4):
            for power in available:
                level=min(level+(power-D)*H/len(available),capacity)
                if level < -1e-8:
                    return False
        return True
    lo,hi=0.,D*H
    for _ in range(45):
        mid=(lo+hi)/2
        if works(mid):
            hi=mid
        else:
            lo=mid
    return hi


l2,p2=updated()
rows=[]
sectors_out=[]
for name,L,P in [('2010',l,p),('2013_VIP4',l2,p2)]:
    src=np.interp(x,L,P,period=360)
    cap=1-max(u/.2/src)
    avail=src-u/.2
    for i in range(0,360,30):
        ix=(x>=i)&(x<i+30)
        sectors_out.append([name,i,int(sum(ix)),int(sum(avail[ix]<D)),
                            min(avail[ix]-D),min(avail[ix]-F*src[ix])])
    for n in [3600,7200]:
        curve=np.interp((np.arange(n)+.5)*360/n,L,P,period=360)
        avg=curve.mean()
        for rate in [D/avg,F,cap]:
            assert rate<=cap+1e-12
            for eff in [1.,.9]:
                # Capacity is expressed in deliverable GWh. Loss only on charging.
                spare=curve*rate-D
                delivered=D+np.minimum(spare,0)+eff*np.maximum(spare,0)
                if abs(delivered.mean()-D)<1e-8:
                    delivered+=D-delivered.mean()
                # Cumulative deficits over a doubled cycle. No positive net deficit
                # implies a maximizing interval can be chosen within one cycle.
                delta=(D-delivered)*H/n
                s=np.cumsum(np.r_[0.,delta,delta])
                capacity=max(s-np.minimum.accumulate(s))
                bis=simulated_minimum(delivered)
                if bis is None:
                    assert delivered.mean()<D-1e-7
                else:
                    assert abs(capacity-bis)<1e-5
                rows.append([name,n,rate,avg*rate,eff,delivered.mean()-D,
                             capacity if bis is not None else 'infeasible'])
write('dispatch','model steps fraction gross_mean_GW charge_efficiency '
      'net_margin_GW deliverable_storage_GWh',rows)
write('shortfalls','model sector_start_deg samples fixed_failures worst_fixed_margin_GW '
      'worst_fraction_margin_GW',sectors_out)
