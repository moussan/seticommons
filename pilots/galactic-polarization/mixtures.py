"""Synthetic stress tests. All generated signals are incoherent with the background."""
from math import cos, sin, hypot, pi
from random import Random
from hidden import convert, data, save, sectors

def experiment(seed, beacon, pol, cap, target, n=10000):
    rng = Random(seed)
    obs = data()
    counts = [0,0,0,0]
    for _ in range(n):
        # Rotate coordinates so a real beacon is on +Q. Each window has a
        # random background orientation. Use the real intensities and errors.
        sample = []
        for j,(day,nu,i,di,_,dq,_,du) in enumerate(obs):
            if j%3==0:
                gain = rng.gauss(1.,.05)
            angle = rng.uniform(-pi,pi)
            back = (i-beacon)*pol
            q,u = beacon+back*cos(angle), back*sin(angle)
            assert abs(hypot(q-beacon,u)-back)<1.e-6
            # Additional errors on intensity and polarization represent
            # hypothetical extraction scatter, not a fit to ALMA errors.
            scatter = .1*hypot(q,u)
            ii = gain*i+rng.gauss(0,hypot(di,.005*i))
            qq = gain*q+rng.gauss(0,hypot(dq,scatter))
            uu = gain*u+rng.gauss(0,hypot(du,scatter))
            sample.append((day,nu,ii,di,qq,dq,uu,du))
        counts[0] += bool(sectors(convert(sample,False),target,cap,1.))
        counts[1] += bool(sectors(convert(sample,True),target,cap,1.))
        counts[2] += min(hypot(r[4],r[6]) for r in sample) >= target
        counts[3] += min(r[2] for r in sample) >= target
    return dict(seed=seed,n=n,true_carrier_mJy=beacon,true_background_pol=pol,
                assumed_cap=cap, tested_mJy=target,
                central_allowed=counts[0],stress_allowed=counts[1],
                naive_allowed=counts[2],intensity_only_allowed=counts[3])

if __name__ == '__main__':
    cases = [(0,.07,1.,500),(0,.07,1.,1500),(0,.07,.2,500),
             (500,.07,.2,500),(500,.2,.2,500),(500,.2,1.,500),
             (1500,.07,1.,1500),(1500,1.,1.,1500)]
    results = [experiment(4100+i,*case) for i,case in enumerate(cases)]
    save('mixtures',results)
