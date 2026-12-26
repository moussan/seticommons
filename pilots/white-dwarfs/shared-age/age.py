"""Recompute joint and separate settling limits from selected pilot measurements."""
from pathlib import Path
import csv, hashlib, math
ref={'Cr':(18/51.9961)/(74/55.845),'Ni':(8/58.6934)/(74/55.845)}
def cap(lines,T):
    # T can be infinite. Include the physical ceiling log(1)=0 as a line.
    lines=[(0.,0.)]+lines
    points={0.}
    if math.isfinite(T):points.add(T)
    for a,b in lines:
        for c,d in lines:
            if b!=d:
                t=(c-a)/(b-d)
                if 0<=t<=T: points.add(t)
    def lower(t):return min(a+b*t for a,b in lines)
    u=max(sorted(points),key=lower)
    separate=min(a if b<=0 else a+b*T for a,b in lines)
    value=lower(u)
    assert value<=separate+1e-12
    return math.exp(separate),math.exp(value),u

def main():
    src=Path(__file__).resolve().parent.parent/'audit_results.csv'
    assert hashlib.sha256(src.read_bytes()).hexdigest()=='10175310339e77663fc375ac1b6e48de39cc90414560c441e95afef00f5ca0fa'
    with src.open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f))
    assert len(rows)==37 and len({r['source'] for r in rows})==37
    results=[]
    for r in rows:
        assert int(hashlib.sha256(r['source'].encode('ascii')).hexdigest(),16)%3
        fresh=[]; lines=[]
        for x,R in ref.items():
            if r[x+'_use']!='True':continue
            logR=float(r[x])+2*max(0,float(r[x+'_err']))-float(r['Fe'])+2*float(r['Fe_err'])
            a=math.log(10)*logR-math.log(R)
            fresh.append((a,0.))
            tx=float(r[x+'_t'] or 0)
            tf=float(r['Fe_t'] or 0)
            if min(tx,tf)>0 and math.isfinite(tx+tf):lines.append((a,tf/tx-1))
        assert math.isclose(cap(fresh,0)[1],float(r['fresh_high']),rel_tol=1e-11)
        if not lines:continue
        assert math.isclose(cap(lines,1)[0],float(r['pkt_high']),rel_tol=1e-11)
        for t in (1,2,5,25,math.inf):
            separate,joint,u=cap(lines,t)
            results.append([r['source'],t,len(lines),separate,joint,u])
    with open('ceilings.csv','w',newline='') as f:
        tab=csv.writer(f,lineterminator='\n')
        tab.writerow('pilot_source max_age terms separate joint earliest_optimizing_age'.split())
        tab.writerows(results)
    for t in (1,2,5,25,math.inf):
        sub=[r for r in results if r[1]==t]
        print(t,len(sub),sum(r[3]<.5 for r in sub),sum(r[4]<.5 for r in sub))
        assert len(sub)==21
if __name__=='__main__':main()
