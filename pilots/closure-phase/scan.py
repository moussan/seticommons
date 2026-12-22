"""Original test and exploratory diagnostics, with fixed simultaneous cutoff."""
import numpy as np
from model import predict, save, delta, TRI, Y, ERR, FLOOR, CUT

STAR = predict([0],0)[0][0]
weakest = np.sqrt(STAR[:6])[TRI].min(axis=1)
all_data = np.ones(Y.shape,bool)
v2 = all_data.copy()
v2[6:] = False
safe = v2.copy()
safe[6:] = weakest>.02
masks = {'all':all_data,'V2':v2,'CP':~v2,'stable':safe,'stable_CP':safe&~v2,
         'red_half':np.tile(np.arange(6)>=3,(10,1))}
for floor in [.01,.015,.025,.03,.04]:
    mask = v2.copy()
    mask[6:] = weakest>floor
    masks['min'+str(floor)] = mask

def test(label, rows, curves, f=.01, count=3600, **args):
    theta = np.arange(count)*2*np.pi/count
    half = np.pi/count if not args.get('incoherent') else 0.
    H,B = predict(theta,f,halfstep=half,**args)
    S = predict([0],0,**args)[0][0]
    R = abs(delta(H,Y))
    if label=='nominal':
        details = []
        for i,t in enumerate(theta[::5]):
            d = R[5*i]/np.hypot(ERR,FLOOR)
            details.append([np.degrees(t),d[v2].max(),d[safe&~v2].max(),d[safe].max()])
        save('angles','degrees V2 stable_CP stable_joint',details)
    for mult in (1,2):
        e = np.hypot(ERR,FLOOR*mult)
        d = R/e
        lower = np.maximum(0,(R-B)/e)
        ref = abs(delta(S,Y))/e
        for name,mask in masks.items():
            if label!='nominal' and name not in ('stable','all','V2','stable_CP'):
                continue
            high = d[:,mask].max(axis=1)
            score = lower[:,mask].max(axis=1)
            k = high.argmin()
            rows.append([label,f,mult,name,mask.sum(),count,ref[mask].max(),high[k],
                         np.degrees(theta[k]),(high<=CUT).sum(),
                         score.min() if half else 'NA', (score>CUT).sum() if half else 'NA'])
        if label.startswith('flux') or label=='nominal':
            for name in ['stable','V2','stable_CP']:
                mask=masks[name]
                scores=d[:,mask].max(axis=1)
                curves.append([f,mult,name,scores.min(),(scores<=CUT).mean()])


def main():
    rows,curves = [],[]
    test('nominal',rows,curves)
    for label,kw in [('fine',dict(count=7200,order=17)),('scale_lo',dict(scale=1.00069)),
                     ('scale',dict(scale=1.00481)),('scale_hi',dict(scale=1.00893)),
                     ('alpha_lo',dict(alpha=.1304)),('alpha_hi',dict(alpha=.1504)),
                     ('power_average',dict(incoherent=True)),('companion',dict(kind='companion')),
                     ('shadow',dict(kind='shadow')),('spot',dict(kind='spot')),
                     ('inner',dict(radius=1.2)),('outer',dict(radius=2.))]:
        test(label,rows,curves,**kw)
    for i in [1,2,3,4,5,6,7,8,9,12,15]:
        test('flux'+str(i),rows,curves,f=i/1000)
    save('tests','case flux floor_multiple mask observations centers star_max best_max '
         'angle_deg passing_centers lower_bound excluded_cells',rows)
    save('contrast','flux floor_multiple mask best_max passing_fraction',sorted(curves))
    report=[]
    for n,m in masks.items():
        d=abs(delta(STAR,Y))/np.hypot(ERR,FLOOR)
        report.append([n,m.sum(),d[m].max(),(d[m]>CUT).sum(),CUT])
    save('baseline','mask observations star_max failures cutoff',report)


if __name__=='__main__':
    main()
