"""Post-plan checks for external Faraday rotation and polarization loss."""
from math import cos, sin, sqrt, log, degrees, hypot
from hidden import data, convert, maximum, sectors, save

def rotate(records,rm):
    # Remove a prescribed electric-vector position angle rotation.
    c = 299792458.
    reference = (c/215.1e9)**2
    out = []
    for day,nu,i,di,q,dq,u,du in records:
        angle = -2*rm*((c/(nu*1.e9))**2-reference)
        # Error model uses only the norm of the two errors and a disk in Q,U.
        out.append((day,nu,i,di,q*cos(angle)-u*sin(angle),dq,
                    q*sin(angle)+u*cos(angle),du))
    return out

if __name__ == '__main__':
    records = data()
    rotation, losses = [], []
    for stress in [False,True]:
        label = 'stress' if stress else 'central'
        obs = convert(records, stress)
        # Required degree of linear polarization to exclude 1.5 Jy.
        b = 1500.
        critical = min((i+hypot(q,u)+r)/b-1 for i,q,u,r in obs)
        assert sectors(obs,b,1.,critical-1e-8)
        assert not sectors(obs,b,1.,critical+1e-8)
        jitter = degrees(sqrt(-log(critical)/2))
        losses.append(dict(error_model=label,critical_linear_fraction=critical,
                           gaussian_EVPA_rms_deg=jitter))
        for rm in range(-1000000,1000001,125000):
            test = convert(rotate(records,rm),stress)
            value,evpa = maximum(test,1.,1.)
            rotation.append(dict(error_model=label,RM_rad_per_m2=rm,
                            ceiling_mJy=value,EVPA_at_215p1GHz_deg=evpa))
    save('rotation',rotation)
    save('losses',losses)
