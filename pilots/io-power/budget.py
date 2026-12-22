"""All powers in GW and times in hours. Write only derived quantities."""
import csv
import numpy as np
from extract import spots,power

H = 12.96
D = 500.
F = .70
x,u,err = spots()
l,p = power()


def write(name,fields,rows):
    with open(name+'.csv','w',newline='') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow(fields.split())
        for row in rows:
            w.writerow([format(v,'.7g') if isinstance(v,(float,np.floating)) else v for v in row])


def supply(longitude):
    return np.interp(longitude,l,p,period=360)


def sectors(width=30,origin=0,lag=0,scale=1,eta=.20,bar=0,quantile=.5,extra=0):
    # Increasing System III longitude. Shift source relative to spot if specified.
    n = 360//width
    labels = np.floor(((x-origin)%360)/width).astype(int)
    counts = np.bincount(labels,minlength=n)
    if counts.min()==0:
        raise ValueError("No interpolation across unobserved UV sectors")
    angles = origin + np.arange(n)[:,None]*width+(np.arange(width*10)+.5)/10
    source = scale*supply(angles+lag).mean(axis=1)+extra
    photon = np.array([np.quantile(np.maximum(0,u+bar*err)[labels==i],quantile)
                       for i in range(n)])
    return counts,source,photon/eta


def storage(a,load=D):
    # Maximum circular interval deficit, allowing surplus to spill.
    if a.mean()<load-1e-9:
        return None
    gap = (load-a)*H/len(a)
    return max(0.,max(np.cumsum(np.roll(gap,j)).max() for j in range(len(a))))


def dispatch(a,cap,load=D):
    # Starting full makes this the most favorable initial state.
    state=cap
    for delta in np.tile((a-load)*H/len(a),3):
        state=min(cap,state+delta)
        if state < -1e-7:
            return False
    return True


def results():
    counts,s,r = sectors()
    a = s-r
    write('sectors','start_deg plotted_samples supply_GW minimum_input_GW '
          'available_GW fixed_margin_GW fractional_margin_GW',
          zip(range(0,360,30),counts,s,r,a,a-D,a-F*s))
    rows = []
    for name,args in [
        ('baseline',{}),('rounded_model_low',dict(extra=-10)),('rounded_model_high',dict(extra=10)),
        ('plasma_low',dict(scale=.8)),('plasma_high',dict(scale=1.2)),
        ('yield_18pct',dict(eta=.18)),('yield_10pct',dict(eta=.1)),
        ('yield_25pct',dict(eta=.25)),('all_energy_to_UV',dict(eta=1)),
        ('lower_bars',dict(bar=-1)),('upper_bars',dict(bar=1)),
        ('lag_minus10',dict(lag=-10)),('lag_plus10',dict(lag=10)),
        ('lag_minus20',dict(lag=-20)),('lag_plus20',dict(lag=20)),
        ('upper_quartile',dict(quantile=.75)),('brightest',dict(quantile=1.)),
        ('offset15',dict(origin=15)),('width45',dict(width=45)),('width60',dict(width=60))]:
        count,src,req = sectors(**args)
        avail = src-req
        cap = storage(avail) if min(avail)>=0 else None
        if cap is not None:
            assert dispatch(avail,cap)
            if cap>1e-5:
                assert not dispatch(avail,cap-1e-5)
        rows.append([name,len(avail),count.min(),avail.min(),avail.mean(),
                     min(avail/src),int(sum(avail<D)),int(sum(avail<F*src)),
                     cap if cap is not None else 'infeasible'])
    write('stress','case sectors min_count fixed_cap_GW mean_cap_GW fraction_cap '
          'fixed_fail_sectors fraction_fail_sectors buffer_GWh',rows)
    rows = []
    for name,scale,lag,eta,bar in [('baseline',1,0,.2,0),('lower',1,0,.2,-1),
            ('upper',1,0,.2,1),('plus10',1,10,.2,0),('minus10',1,-10,.2,0),
            ('plasma_high',1.2,0,.2,0),('plasma_low',.8,0,.2,0),
            ('perfect',1,0,1,0),('yield18',1,0,.18,0)]:
        src = scale*supply(x+lag)
        avail = src-np.maximum(0,u+bar*err)/eta
        rows.append([name,avail.min(),x[avail.argmin()],min(avail/src),x[(avail/src).argmin()],
                     sum(avail<D),sum(avail<F*src)])
    write('instant','case fixed_cap_GW fixed_tight_deg fraction_cap fraction_tight_deg '
          'fixed_fail_samples fraction_fail_samples',rows)
    write('loads','load_GW buffer_GWh',
          [(i,storage(a,i) if i<=a.mean() else 'infeasible') for i in range(400,701,5)])


if __name__=='__main__':
    results()
