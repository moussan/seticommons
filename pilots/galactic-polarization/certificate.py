"""Independent algebraic certificates for this dataset. No angular optimizer."""
import csv
import cmath
from math import degrees
from pathlib import Path

with Path(__file__).with_name('measurements.csv').open() as stream:
    observations = list(csv.DictReader(stream))
with open('limits.csv') as stream:
    cases = list(csv.DictReader(stream))
assert len(cases)==24

def records(wide):
    result = []
    for row in observations:
        value = float(row['I_mJy'])
        vector = complex(float(row['Q_mJy']), float(row['U_mJy']))
        radius = 0.
        if wide:
            value = 1.1*(1.01*value + 2*float(row['dI']))
            err = complex(float(row['dQ']),float(row['dU']))
            radius = 1.1*(.30*abs(vector)+2*abs(err))
            vector *= 1.1
        result.append((value,vector,radius))
    return result

def certify(obs,k,f):
    # Necessary upper bound on B from every window by triangle inequality.
    bounds = [min(i,(k*i+abs(v)+r)/(f+k)) for i,v,r in obs]
    b = min(bounds)
    j = bounds.index(b)
    z = obs[j][1]
    ray = z/abs(z)
    # If the same angle works everywhere, it attains the global upper bound.
    slack = [k*(i-b)+r-abs(v-f*b*ray) for i,v,r in obs]
    assert min(slack)>-1.e-8
    return b,j,ray,slack

largest = 0.
for row in cases:
    obs = records(row['error_model']=='stress')
    k = float(row['background_cap'])
    f = float(row['carrier_fraction'])
    b,j,ray,slack = certify(obs,k,f)
    assert j==4
    if row['angle_rule']=='fixed':
        assert abs(degrees(cmath.phase(ray))/2-float(row['EVPA_deg']))<1.e-5
    largest = max(largest, abs(b-float(row['ceiling_mJy'])))
    for flux in [500,1500]:
        assert int(row['excludes_'+str(flux)])==int(b<flux)
assert largest < 1.e-6
print('24 algebraic certificates. Largest discrepancy from printed mJy',largest)

with open('decomposition.csv') as file:
    example = list(csv.DictReader(file))
assert len(example)==6
for row,(i,p,_) in zip(example,records(False)):
    z = complex(float(row['beacon_Q']),float(row['beacon_U']))
    other = complex(float(row['residual_Q']),float(row['residual_U']))
    assert abs(abs(z)-500)<1.e-6 and abs(other+z-p)<1.e-6
    assert abs(i-500-float(row['residual_I']))<1.e-6 and abs(other)/(i-500)<.20
    assert abs(p)<190

# Post-plan inversion for a prescribed flux. A larger ratio is unphysical.
with open('required.csv','w',newline='') as file:
    writer = csv.writer(file,lineterminator='\n')
    writer.writerow(['error_model','beacon_mJy','minimum_background_fraction','bottleneck_GHz',
                     'bottleneck_day','permitted_at_unit_cap'])
    for stress in [False,True]:
        obs = records(stress)
        for b in [500.,1000.,1500.]:
            lower = [max(0.,b-abs(v)-r)/(i-b) for i,v,r in obs]
            k = max(lower)
            j = lower.index(k)
            z = obs[j][1]
            # An explicit common polarization angle attains the triangle bound.
            assert max(abs(v-b*z/abs(z))-k*(i-b)-r for i,v,r in obs)<1.e-7
            writer.writerow(['stress' if stress else 'central',int(b),f'{k:.10f}',
                             observations[j]['GHz'], observations[j]['date'],int(k<=1)])
