"""Noise-free geometry checks, including angle wrapping and destructive cancellation."""
from math import cos,sin,hypot,pi
from random import Random
from hidden import sectors,maximum

rng = Random(907)
for j in range(1000):
    flux = rng.uniform(1,2000)
    k = rng.choice([.2,1.])
    angle = rng.uniform(-pi,pi)
    f = rng.choice([1.,.8])
    rows = []
    for _ in range(6):
        back = rng.uniform(5.,2000.)
        pol = rng.uniform(0.,k)
        pa = rng.uniform(-pi,pi)
        rows.append((back+flux,f*flux*cos(angle)+pol*back*cos(pa),
                     f*flux*sin(angle)+pol*back*sin(pa),0.))
    assert sectors(rows,flux,k,f)

for angle in [0.,1.e-5,pi,2*pi-.001,1.9]:
    # Opposite 60 mJy Stokes vectors at total intensity 100 mJy.
    # A perpendicular beacon yields sqrt(60^2+B^2) <= 100-B, hence B <= 32.
    z = (60*cos(angle),60*sin(angle))
    rows = [(100,x*z[0],x*z[1],0.) for x in (-1,1)]
    assert abs(maximum(rows,1.,1.)[0]-32.) < 1.e-8
    assert not sectors(rows,32.01,1.,1.)
    assert sectors(rows,31.99,1.,1.)
assert abs(maximum([(100,0,0,0)],1.,1.)[0]-50.)<1.e-8
assert abs(maximum([(100,0,0,0)],.2,.8)[0]-20.)<1.e-8
print('1000 physical mixtures, five opposing pairs and two exact cancellations passed.')
