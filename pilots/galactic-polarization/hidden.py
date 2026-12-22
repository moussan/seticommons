"""Maximum unresolved carrier via intersection of arcs on the Q,U circle."""
import csv
from math import acos, atan2, cos, degrees, hypot, pi, sin
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAU = 2*pi

def save(name, rows):
    with open(name+'.csv', 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.10g') if isinstance(v,float) else v
                             for k,v in row.items()})

def data():
    with (HERE/'measurements.csv').open() as f:
        return [(r['date'], float(r['GHz']), *[float(r[k]) for k in
                  ['I_mJy','dI','Q_mJy','dQ','U_mJy','dU']]) for r in csv.DictReader(f)]

def convert(records, stress):
    out = []
    for day, freq, i, di, q, dq, u, du in records:
        # Maximally favourable true flux scale, error ball and intensity.
        gain = 1.1 if stress else 1.
        extra = .01*i + 2*di if stress else 0.
        radius = .30*hypot(q,u) + 2*hypot(dq,du) if stress else 0.
        out.append((gain*(i+extra), gain*q, gain*u, gain*radius))
    return out

def sectors(rows, b, k, f):
    intervals = [(0., TAU)]
    for i,q,u,r in rows:
        if b > i:
            return []
        mag = hypot(q,u)
        radius = k*(i-b)+r
        length = f*b
        if radius >= mag+length:
            continue
        if radius < abs(mag-length):
            return []
        z = (mag**2+length**2-radius**2)/(2*mag*length)
        half = acos(max(-1.,min(1.,z)))
        mid = atan2(u,q) % TAU
        allowed = [(mid-half+n,mid+half+n) for n in (-TAU,0,TAU)]
        intervals = [(max(a,c),min(d,h)) for a,h in intervals for c,d in allowed
                     if max(a,c)<=min(d,h)]
        if not intervals:
            return []
    return intervals

def maximum(rows, k, f):
    # For fixed angle the feasible fluxes form an interval containing zero.
    assert sectors(rows, 0., k, f)
    lo, hi = 0., max(r[0] for r in rows)+1.
    for _ in range(55):
        mid = (lo+hi)/2
        if sectors(rows, mid, k, f):
            lo = mid
        else:
            hi = mid
    a,h = sectors(rows, lo, k, f)[0]
    theta = (a+h)/2
    for i,q,u,r in rows:
        assert hypot(q-f*lo*cos(theta),u-f*lo*sin(theta)) <= k*(i-lo)+r+1e-7
    return lo, (degrees(theta)/2+90)%180-90

def groups(records, model):
    if model == 'fixed':
        return [records]
    if model == 'by_frequency':
        return [[r for r in records if r[1]==nu] for nu in sorted({r[1] for r in records})]
    assert model == 'free'
    return [[r] for r in records]

def limit(records, model, k, f, stress):
    return min(maximum(convert(g,stress),k,f)[0] for g in groups(records, model))

def run():
    obs = data()
    assert len(obs)==6
    outputs = []
    for stress in (False,True):
        for k in (1.,.20):
            for f in (1.,.80):
                for model in ('fixed','by_frequency','free'):
                    b = limit(obs, model, k, f, stress)
                    angle = maximum(convert(obs, stress),k,f)[1] if model=='fixed' else ''
                    outputs.append(dict(error_model='stress' if stress else 'central',
                        background_cap=k, carrier_fraction=f, angle_rule=model,
                        ceiling_mJy=b, EVPA_deg=angle,
                        excludes_500=int(b<500), excludes_1500=int(b<1500)))
    save('limits',outputs)
    examples = []
    # Exhibit a single solution at 500 mJy for the more restrictive background.
    b = 500.
    theta = maximum(convert(obs,False),.20,1.)[1]*pi/90
    for day,nu,i,_,q,_,u,_ in obs:
        qr,ur = q-b*cos(theta),u-b*sin(theta)
        p = hypot(qr,ur)/(i-b)
        assert p<=.20
        examples.append(dict(date=day,GHz=nu,net_linear_mJy=hypot(q,u),
                             beacon_I=b,beacon_Q=b*cos(theta),beacon_U=b*sin(theta),
                             residual_I=i-b,residual_Q=qr,residual_U=ur,
                             residual_linear_fraction=p))
    save('decomposition',examples)

if __name__ == '__main__':
    run()
