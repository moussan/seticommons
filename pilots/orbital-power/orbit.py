"""Kepler quadrature and independent spin, orbit and GR comparisons."""
import math as m
import model as a


def state(mean):
    # Unit semimajor axis, unit mean motion. Equal steps in mean anomaly.
    E = mean
    for _ in range(5):
        E -= (E-a.e*m.sin(E)-mean)/(1-a.e*m.cos(E))
    x,y = m.cos(E),m.sin(E)
    b = m.sqrt(1-a.e*a.e)
    rate = 1/(1-a.e*x)
    return complex(x-a.e,b*y), complex(-y,b*x)*rate


def cross(u,v):
    return (u.conjugate()*v).imag


def integrate(N, fraction, angle=0, fixed=False):
    rotation = complex(m.cos(m.radians(angle)),m.sin(m.radians(angle)))
    data = []
    for i in range(N):
        mean = 2*m.pi*(i+.5)/N
        r,v = state(mean)
        w = 1+0j if fixed else rotation*state(mean-2*m.pi*fraction)[1]
        # Extra acceleration on A is also the perturbation in relative motion.
        g = -w * (a.f0*a.L/(a.m1*a.c*a.v))
        # Derivative of the eccentricity vector from the perturbation alone.
        de = -1j*(g*cross(r,v)+v*cross(r,g))
        dlogP = 3*(v.conjugate()*g).real
        data.append((w.real,w.imag,dlogP*a.P,de.real,de.imag/a.e))
    x,y,dP,de,domega = [m.fsum(col)/N for col in zip(*data)]
    return (m.hypot(x,y),dP/(a.gr*a.target),dP,de,m.degrees(domega)*31557600)


def main():
    rows = []
    for name,delay,angle,fixed in [
        ('velocity',0,0,False),('rotated_60',0,60,False),
        ('rotated_90',0,90,False),('reversed',0,180,False),
        ('inertial_axis',0,0,True)]+[('delay',q,0,False) for q in [.05,.10,.15,.18,.20,.25,.50]]:
        result = integrate(8192,delay,angle,fixed)
        coarse = integrate(512,delay,angle,fixed)
        assert abs(result[1]-coarse[1])<1e-11
        if not fixed:
            assert result[0]<1e-12
        if delay==0:
            assert abs(result[1]-(0 if fixed else m.cos(m.radians(angle))))<1e-11
        rows.append([name,delay*a.P,*result,
                     'yes' if result[1]*a.f0>a.bound else 'no'])
    a.table('orbits','steering delay_s mean_momentum_norm work_ratio pdot_shift '
            'edot_per_s apsidal_deg_per_year rejected_by_upper_test',rows)
    # Delay limit in the first quarter of the orbit.
    lo,hi = 0,.25
    for _ in range(32):
        mid = (lo+hi)/2
        if integrate(512,mid)[1]*a.f0>a.bound:
            lo=mid
        else:
            hi=mid
    spin = 4*m.pi**2*a.nu*(-a.nudot)*1e38
    speed = a.n*a.c*a.item('Projected semimajor axis')/a.kappa/a.item('sin i =')
    # Peters & Mathews eccentric quadrupole term using Table IV masses.
    e2 = a.e*a.e
    quad = -(192*m.pi/5)*(a.v/a.c)**5*(a.m1*a.m2/a.M**2)*(
        1+73*e2/24+37*e2**2/96)/(1-e2)**3.5
    reconstructed = (a.obs-a.ext-a.jeans)/a.gr
    assert abs(quad+1.247810e-12)<3e-18
    assert abs(reconstructed-a.ratio)<2e-6
    adjusted = speed*(1+(3-a.m1*a.m2/(3*a.M**2))*(a.v/a.c)**2)
    assert abs(adjusted/a.v1-1)<1e-6
    assert abs(spin*2*a.P/(a.M*a.c**2)-2.3e-17)<.05e-17
    # Constant recoil can leave an apparent line-of-sight period derivative.
    doppler = a.P*a.f0*a.L/(a.M*a.c**2)
    a.table('checks','quantity value',[
        ('speed_projected_orbit_m_s',speed),('fractional_speed_discrepancy',speed/a.v1-1),
        ('eq19_fractional_discrepancy',adjusted/a.v1-1),('quadrupole_pdot',quad),('reconstructed_ratio',reconstructed),
        ('reconstructed_minus_published_ppm',(reconstructed-a.ratio)*1e6),
        ('mass_term_at_I_1e38',spin*2*a.P/(a.M*a.c**2)),
        ('implied_inertia_kg_m2',a.L/spin*1e38),
        ('fixed_beam_max_abs_doppler_pdot',doppler),
        ('largest_apsidal_change_over_formal_sigma',max(abs(r[6]) for r in rows)/.000013),
        ('largest_edot_over_formal_sigma',max(abs(r[5]) for r in rows)/6e-16),
        ('first_quarter_delay_boundary_s',mid*a.P),
        ('aligned_work_identity_ratio',rows[0][4]/(a.gr*a.target))])


if __name__=='__main__':
    main()
