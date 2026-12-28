import sys,time,csv,hashlib
from pathlib import Path
from urllib.request import urlopen,Request
from urllib.error import HTTPError
from extract import header,unpack
online='--online' in sys.argv
folder=Path('data');folder.mkdir(exist_ok=True)
def get(url,start,end=''):
    assert online,'missing data in offline replay'
    for i in range(5):
        try:
            with urlopen(Request(url,headers={'Range':f'bytes={start}-{end}'}),timeout=30) as resp:
                assert resp.status==206 and resp.headers['Content-Range'].startswith(f'bytes {start}-')
                b=resp.read()
                assert len(b)==int(resp.headers['Content-Length'])
                return b
        except HTTPError as e:
            if e.code==404 and start==0:return b''
            if i==4:raise
        except Exception:
            if i==4:raise
        time.sleep(2**i)
def atomic(path,b):
    tmp=path.with_suffix('.partial')
    tmp.write_bytes(b);tmp.replace(path)
def process(k,role):
    key=k.zfill(9)
    u=f'https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/{key[:4]}/{key}/kplr{key}-2010174085026_llc.fits'
    p=folder/(k+'.fits');h=folder/(k+'.head')
    b=p.read_bytes() if p.exists() else h.read_bytes() if h.exists() else get(u,0,20159)
    if not p.exists() and not h.exists():atomic(h,b)
    if not b:return [k,role,'missing']+['']*6+[u,'404',0],[]
    z,i=header(b,0);a,_=header(b,i)
    assert z['KEPLERID']==k and z['QUARTER']=='5'
    r,g,d=[float(x or 'nan') for x in (z.get('RADIUS'),z.get('LOGG'),a.get('CROWDSAP'))]
    rows=[];status='header_cut'
    if role=='control' or (.3<=r<=2 and 4<=g<=5 and 0<d<=1):
        if not p.exists():
            b+=get(u,len(b))
            assert len(b)%2880==0
            atomic(p,b)
            h.unlink(missing_ok=True)
        _,_,_,rows=unpack(k)
        status='keep' if role=='control' or len(rows)>=2500 else 'cadence_cut'
    return [k,role,status,r,g,d,len(rows) if status!='header_cut' else '',rows[0][1] if rows else '',rows[-1][1] if rows else '',u,hashlib.sha256(b).hexdigest(),len(b)],rows
def main():
    seen=0
    with open('cohort.csv','w') as f,open('series.dat','w') as t:
        writer=csv.writer(f,lineterminator='\n');writer.writerow('kic split status radius logg crowd n first last url sha256 bytes'.split())
        for line in (Path('controls.txt').read_text()+Path('diagnostic.txt').read_text()+Path('selection.txt').read_text()).splitlines():
            if seen>=160:break
            k,role=line.split()[:2]
            meta,rows=process(k,role)
            writer.writerow(meta);f.flush()
            if meta[2]=='keep':
                seen+=role!='control'
                print(k,role,*meta[3:7],file=t)
                for row in rows:print(*row,file=t)
    print(seen,'eligible science systems')
    p=Path('INPUT.sha256');digest=hashlib.sha256(Path('cohort.csv').read_bytes()).hexdigest()+'  cohort.csv\n'
    if p.exists():assert p.read_text()==digest,'cohort or data drift'
    else:p.write_text(digest)
if __name__=='__main__':main()
