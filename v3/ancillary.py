"""Diagnostic overlap of shifted sidebands with a real primary transit."""
from summarize import *
from extract import unpack
from collections import Counter
def main():
    out=[]
    for r in read('extra'):
        k=r['kic'];v={c:t for c,t,x in unpack(k)[-1]}
        P=float(r['period']);half=float(r['duration'])/48;dt=.02043365
        rows=[x for x in read('pairs') if x['kic']==k and num(x,'paired')]
        overlap=[]
        for x in rows:
            mid=float(x['t']);off=float(x['off']);maximum=0
            for i,t in v.items():
                if abs(t-off)>.06 or any(j not in v for j in range(i-2,i+3)):continue
                sides=[[v[i+d*z] for z in range(32,53) if i+d*z in v] for d in (-1,1)]
                if min(map(len,sides))<12:continue
                maximum=max(maximum,max(sum(min(abs(a-mid),abs(a-mid-P))<=half+dt/2 for a in side) for side in sides))
            overlap.append(maximum)
        out.append(dict(kic=k,pairs=len(rows),with_overlap=sum(a>0 for a in overlap),max_samples=max(overlap),raw_area=float(r['radius'])**2))
    write('overlap',out)
    matches={r['kepid']:r for r in read('nasa')}
    write('annotation',[dict(kic=r['kic'],koi=r['koi'],nasa_name=matches.get(r['kic'],{}).get('kepler_name','absent_from_limited_reply')) for r in read('plan') if r['type']!='planet' and r['band']=='near' and r['width']=='short'])
if __name__=='__main__':main()
