from extract import *
import sys,hashlib,time
from urllib.request import urlopen
from urllib.error import HTTPError
from concurrent.futures import ThreadPoolExecutor
def load(k):
    key=k.zfill(9);u=f'https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/{key[:4]}/{key}/kplr{key}-2010174085026_llc.fits'
    p=Path('data',k+'.fits')
    if not p.exists():
        assert '--online' in sys.argv
        for i in range(4):
            try:
                b=urlopen(u,timeout=30).read();assert b.startswith(b'SIMPLE') and len(b)%2880==0
                break
            except HTTPError as e:
                if e.code==404:b=b'';break
                if i==3:raise
            except Exception:
                if i==3:raise
            time.sleep(2**i)
        temp=p.with_suffix('.partial');temp.write_bytes(b);temp.replace(p)
    b=p.read_bytes()
    if not b:return (k,u,'404',0,'missing','','',''),[]
    h,j=header(b,0);a,j=header(b,j)
    _,_,d,rows=unpack(k)
    full=[struct.unpack_from('>d4xif20xi',b,j+i*int(a['NAXIS1'])) for i in range(int(a['NAXIS2']))]
    assert all(y[1]-x[1]==1 for x,y in zip(full,full[1:]))
    status='keep' if 0<d<=1 and len(rows)>=2500 else 'cut'
    return (k,u,hashlib.sha256(b).hexdigest(),len(b),status,d,len(rows),h['CHANNEL']),full
def main():
    Path('data').mkdir(exist_ok=True)
    with open('plan.csv') as stream:plan=list(csv.DictReader(stream))
    with open('extra.csv') as stream:plan+=list(csv.DictReader(stream))
    with ThreadPoolExecutor(3) as pool,open('manifest.csv','w') as f,open('series.dat','w') as ts:
        w=csv.writer(f,lineterminator='\n');w.writerow('kic url sha256 bytes status crowd valid channel'.split())
        for r,(meta,full) in zip(plan,pool.map(load,[r['kic'] for r in plan])):
            w.writerow(meta)
            if meta[4]!='keep':continue
            print(meta[0],meta[5],*(r[t] for t in 'period epoch duration depth impact radius'.split()),len(full),file=ts)
            for t,c,x,q in full:
                print(t if math.isfinite(t) else -1,x if math.isfinite(x) and x>0 else 0,q,file=ts)
if __name__=='__main__':main()
