"""Sensitivity in the space of the published decay ratio, no synthesized TOAs."""
from statistics import NormalDist
from random import Random
from math import sqrt
import model as a

N = 250000
normal = NormalDist()
rng = Random(73212026)
noise = [rng.gauss(0,1) for _ in range(N)]
rows = []


def trial(label,shift,scatter=1):
    # Fixed published threshold even in the underreported-scatter control.
    upper = (a.z-shift/a.sigma)/scatter
    lower = ((a.target-shift)/a.sigma-a.z)/scatter
    flag = sum(x>upper for x in noise)
    exclude = sum(x<lower for x in noise)
    rates = [normal.cdf(-upper), normal.cdf(lower)]
    for count,p in zip((flag,exclude),rates):
        assert abs(count/N-p)<6*sqrt(p*(1-p)/N)+5/N
    rows.append([label,shift*1e6,scatter,N,flag,flag/N,rates[0],exclude,exclude/N,rates[1]])


trial('no_brake',0)
trial('aligned_0.001',a.K*.001)
trial('aligned_0.005',a.target)
trial('rotated_60_0.005',.5*a.target)
trial('rotated_90_0.005',0)
trial('natural_equal_work',a.target)
trial('no_brake_skip_external',a.ext/a.gr)
trial('no_brake_skip_galactic',a.gal/a.gr)
trial('no_brake_true_sigma_doubled',0,2)
trial('aligned_0.005_true_sigma_doubled',a.target,2)
trial('aligned_0.005_lower_luminosity',a.target*2.5/2.9)
a.table('trials','scenario true_excess_ppm true_over_assumed_sigma N flag_count '
        'flag_rate analytic_flag reject_0.005_count reject_0.005_rate analytic_reject',rows)
