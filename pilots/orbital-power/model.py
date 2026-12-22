"""Double Pulsar photon recoil. Use a clean output folder."""
import csv
import hashlib
from math import cos, pi, sqrt, radians, degrees, acos
from pathlib import Path
import re
from statistics import NormalDist
import subprocess
from urllib.request import urlopen

URL = 'https://arxiv.org/pdf/2112.06795v2'
SHA = '9d1b5b4dc304b1d6b1b11059a26d96ca97d1c0d43857523058f973c12bddc6a4'


def table(name, header, rows):
    with open(name+'.csv','w',newline='') as f:
        t = csv.writer(f,lineterminator='\n')
        t.writerow(header.split())
        for row in rows:
            t.writerow([format(x,'.10g') if isinstance(x,float) else x for x in row])


def page(n):
    path = Path('kramer.pdf')
    if not path.exists():
        with urlopen(URL, timeout=35) as f:
            data = f.read(4_000_000)
        assert hashlib.sha256(data).hexdigest() == SHA
        path.write_bytes(data)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    s = subprocess.check_output(['pdftotext','-layout','-f',str(n),'-l',str(n),
                                 str(path),'-']).decode()
    return s.replace('−','-').replace('×','x')


def number(s,pattern):
    v = re.findall(pattern,s)
    assert len(v)==1, (pattern,len(v))
    return float(v[0])


t, u = page(20),page(23)
def item(label):
    return number(t,label+r'.*?(-?\d+\.\d+)\(')


c, G, GM0 = 299792458.,6.67430e-11,1.3271244e20
kappa = 1-1.550519768e-8
P = item('Orbital period,')*86400/kappa
e = item('Eccentricity')
m1 = item('Mass of pulsar A')*GM0/G
m2 = item('Mass of pulsar B')*GM0/G
M = m1+m2
nu = item('Rotational frequency')*kappa
nudot = item('First freq')*1e-15*kappa**2
obs = item('Change of orbital period')*1e-12
shk = number(u,r'(\d+\.\d+)\(15\) x? ?10-16.*\(39\)')*1e-16
gal = number(u,r'(-\d+\.\d+)\(\+25/-24\).*10-16')*1e-16
ext = number(u,r'(-\d+\.\d+)\(\+11/-10\).*10-16')*1e-16
jeans = number(u,r'(\d+\.\d+)\(2\).*10-17.*\(43\)')*1e-17
gr = number(u,r'(-\d+\.\d+)\(\+6/-7\).*10-12.*\(47\)')*1e-12
ratio = number(u,r'(0\.\d+)\(\d+\) . +\(48\)')
sigma = number(u,r'0\.\d+\((\d+)\) . +\(48\)')*1e-6
assert abs(shk+gal-ext)<1e-25 and 0.99<ratio<1.01 and sigma==63e-6
n = 2*pi/P
v = (G*M*n)**(1/3)
v1 = v*m2/M
E = .5*m1*m2/M*v*v
L = jeans*M*c*c/(2*P)
# Work = f L v1/c per second for aligned velocity-tracking emission.
work = L*v1/c
K = (1.5*P*work/E)/abs(gr)
f0 = .005
z = NormalDist().inv_cdf(.95)
y = ratio-1
bound = (y+z*sigma)/K
target = K*f0
assert 0 < bound < f0


def main():
    table('budget','quantity value',[
        ('rms_speed_A_m_s',v1),('binding_energy_J',E),('spin_power_W',L),
        ('GR_loss_W',abs(gr)*2*E/(3*P)),('decay_ratio_gain_per_unit_f',K),
        ('estimate_signed_f',y/K),('sigma_f',sigma/K),('upper95_signed_f',bound),
        ('upper95_directed_at_rms_W',bound*L),('upper95_work_W',bound*work),
        ('target_directed_at_rms_W',f0*L),('target_work_W',f0*work),
        ('target_pdot_shift',gr*target),('target_fraction_at_pericentre',f0*sqrt((1+e)/(1-e))),
        ('target_tension_sigma',(target-y)/sigma),('minimum_offset_deg',degrees(acos(bound/f0))),
        ('upper95_two_sided_f',(y+NormalDist().inv_cdf(.975)*sigma)/K),
        ('power90_threshold_f',(z+NormalDist().inv_cdf(.9))*sigma/K)])
    rows = []
    for f in [.001,.005]:
        for angle in [0,30,45,60,65,70,75,90,120,180]:
            eff = 0.0 if angle == 90 else f*cos(radians(angle))
            distance = (K*eff-y)/sigma
            rows.append([f,angle,eff,eff*work,eff*K*1e6,distance,
                         'yes' if distance>z else 'no'])
    table('angles','f offset_deg aligned_f work_removed_W excess_ppm '
          'model_minus_data_sigma rejected_by_upper_test',rows)
    alt = number(u,r'(0\.\d+)\(64\)')-1
    # Each change is separate. Correction omissions are deliberate failure controls.
    rows = []
    for label,resid,err,factor in [
        ('baseline',y,sigma,1),('weak_spin',y,sigma,2.5/2.9),
        ('strong_spin',y,sigma,3.3/2.9),('alternative_ratio_prior',alt,64e-6,1),
        ('double_error',y,2*sigma,1),('triple_error',y,3*sigma,1),
        ('omit_external',y+ext/gr,sigma,1),('omit_shklovskii',y+shk/gr,sigma,1),
        ('omit_galactic',y+gal/gr,sigma,1),('omit_mass_loss',y+jeans/gr,sigma,1),
        ('external_plus_2sigma',y-2.2e-17/gr,sigma,1),
        ('external_minus_2sigma',y+2.2e-17/gr,sigma,1)]:
        limit = (resid+z*err)/(K*factor)
        rows.append([label,resid*1e6,err*1e6,factor,limit,
                     'yes' if f0>limit else 'no'])
    table('stress','case residual_ppm sigma_ppm luminosity_factor upper95_signed_f '
          'reject_aligned_0.005',rows)


if __name__ == '__main__':
    main()
