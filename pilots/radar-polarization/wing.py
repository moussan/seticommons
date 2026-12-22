"""Post hoc denominator check with extra channels on the third track only."""
import numpy as np
from core import image,save,system,solve,sample

def main():
    a=image()
    rows=[]
    for tag,opts in [('base',{}),('left',dict(shift=-1)),('right',dict(shift=1)),
                     ('wide',dict(px=7)),('gain10',dict(gain=.1)),('noise6',dict(noise=6)),
                     ('combined',dict(px=7,noise=6,gain=.2))]:
        for extra in [0,3]:
            sys=system(a,2,extra=extra,**opts)
            f=solve(sys,3)
            rows.append(dict(test=tag,first_bin=-8-extra,last_bin=8,
                             original_centers_max=max(f[extra:]),all_centers_max=max(f),
                             worst_bin=np.argmax(f)-7-extra))
    save('wing',rows)
    fits=[]
    for j,extra in [(0,0),(1,0),(2,0),(2,3)]:
        A,v,scale=sample(a,j,extra=extra)
        q=np.linalg.lstsq(A,v,rcond=None)[0]
        n=len(q)-2
        assert max(abs(A@q-v))*scale<=5
        for i,y in enumerate(q[1:-1]):
            k=i-(n+extra)//2
            fits.append(dict(track=j+1,extra=extra,bin=k,Hz=k/60,fitted_power=y))
    save('fits',fits)

if __name__=='__main__':main()
