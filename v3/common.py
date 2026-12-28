"""Exploratory cross-channel checks at the same spacecraft cadence number."""
from extract import *
from summarize import read,write
from statistics import median,mean
import bisect
def main():
    ids=[r['kic'] for r in read('plan') if r['type']=='planet']
    curves={};times={}
    for k in ids:
        b=Path('data',k+'.fits').read_bytes();_,i=header(b,0);a,i=header(b,i)
        raw=[struct.unpack_from('>d4xif20xi',b,i+j*int(a['NAXIS1'])) for j in range(int(a['NAXIS2']))]
        curves[k]={c:(t,x,q) for t,c,x,q in raw}
        times[k]=[(t,c) for t,c,x,q in raw if math.isfinite(t)]
    rows=[]
    for r in read('pairs'):
        k=r['kic']
        if k not in curves:continue
        for label in ('t','off'):
            t=float(r[label]);ls=times[k];j=bisect.bisect_left(ls,(t,-1))
            delta,c=min((abs(x-t),i) for x,i in ls[max(0,j-1):j+1])
            if delta>.02:continue
            q=curves[k][c][2]
            others=[u[c][2] for key,u in curves.items() if key!=k and c in u]
            rows.append(dict(kic=k,center=label,cadence=c,flagged=int(bool(q)),others_flagged=sum(bool(x) for x in others),others=len(others)))
    write('common',rows)
    # Independent reference stream for both signs of the real paired windows.
    for k in ids:
        hits=[];centers=[]
        v={c:x for c,(t,x,q) in curves[k].items() if math.isfinite(t) and math.isfinite(x) and x>0 and q==0}
        for c,x in v.items():
            if not all(j in v for j in range(c-2,c+3)):continue
            sides=[[v[c+z*j] for j in range(32,53) if c+z*j in v] for z in (-1,1)]
            if min(map(len,sides))<12:continue
            centers.append(curves[k][c][0])
            core=sorted(v[j] for j in range(c-2,c+3))
            base=mean(map(median,sides))
            if core[3]<=.995*base and core[2]<=.993*base:hits.append(centers[-1])
        for r in read('pairs'):
            if r['kic']!=k:continue
            for field,hit,elig in [('t','obs','core'),('off','negative','off_core')]:
                assert int(r[hit])==any(abs(t-float(r[field]))<=.06 for t in hits)
                assert int(r[elig])==any(abs(t-float(r[field]))<=.06 for t in centers)
if __name__=='__main__':main()
