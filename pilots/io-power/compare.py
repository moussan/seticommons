"""Post-plan comparison against the companion paper and model stress tests."""
import numpy as np
from budget import x,u,err,l,p,D,F,H,storage,dispatch,write,sectors
from extract import updated


def evaluate(label,lon,power):
    phase = (np.arange(3600)+.5)/10
    src = np.interp(x,lon,power,period=360)
    fine = np.interp(phase,lon,power,period=360)
    mean = fine.mean()
    profile = fine.reshape(12,300).mean(axis=1)
    req = u/.20
    avail = src-req
    # Equal time-average variable collector, drawing in proportion to generation.
    frac = D/mean
    bright = sectors(quantile=1)[2]
    typical = sectors()[2]
    scale = np.max((D+req)/src)
    frac_cap = np.min(avail/src)
    assert np.min(src*scale-req-D)>-1e-8
    assert np.min((1-frac_cap)*src-req)>-1e-8
    assert np.min((1-frac_cap-.00001)*src-req)<0
    cap = storage(profile-bright)
    assert dispatch(profile-bright,cap)
    row = [label,mean,avail.min(),sum(avail<D),frac_cap,sum(avail<F*src),
           frac,sum(avail<frac*src),scale,scale**2,max(req/(src-D)),
           min(profile-typical),min(profile-bright),cap]
    checks = []
    for beta in [1.,.9,.75,.5]:
        for eta in [.2,.18,.10,.05]:
            reserve = u*beta/eta
            room = src-reserve
            checks.append([label,beta,eta,sum(room<0),sum(room<D),sum(room<F*src),
                           room.min(),np.min(room/src)])
    return row,checks


if __name__=='__main__':
    lon,power = updated()
    # Scale both supplies to the same mean to separate shape from normalization.
    phase=(np.arange(3600)+.5)/10
    factor = np.interp(phase,l,p,period=360).mean()/np.interp(phase,lon,power,period=360).mean()
    results=[evaluate(*v) for v in [('2010',l,p),('2013_VIP4',lon,power),
                                     ('2013_at_2010_mean',lon,power*factor)]]
    write('models','model mean_GW fixed_cap_GW fixed_failures fraction_cap '
          'fraction_failures equal_mean_fraction equal_mean_failures '
          'required_supply_scale required_density_scale required_delivery_at_20pct '
          'median_sector_cap_GW peak_sector_cap_GW peak_sector_buffer_GWh',
          [row for row,_ in results])
    write('coupling','model share_charged effective_yield zero_load_failures '
          'fixed_failures fraction_failures fixed_cap_GW fraction_cap',
          [r for _,checks in results for r in checks])
    # Independent visual readings at well separated cardinal and turning points.
    checks=[]
    for model,angles,manual,L,P in [
            ('2010',[30,60,110,180,200,290,330],[560,650,1000,610,620,900,725],l,p),
            ('2013_VIP4',[15,60,110,180,200,290,330],[935,1090,1325,1060,985,1180,1050],lon,power)]:
        predicted=np.interp(angles,L,P)
        assert abs(predicted-manual).max()<25
        checks.append([model,len(angles),abs(predicted-manual).max(),np.diff(L).max(),
                       L.min()+360-L.max()])
    write('checks','model checkpoints max_visual_difference_GW inner_gap_deg seam_gap_deg',checks)
