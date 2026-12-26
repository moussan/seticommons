import re,sys,hashlib,math
from pathlib import Path
from urllib.request import urlopen
root="https://kmtnet.kasi.re.kr/~ulens/event/2018/"
def fetch(name,url):
    path=Path(name)
    if not path.exists():
        with urlopen(url,timeout=20) as r:
            b=r.read(3000000)
            assert 0<len(b)<3000000
            path.write_bytes(b)
    return path.read_bytes()
def select():
    rows=[]
    for line in fetch("idx4",root).decode().split('<tr align=center>')[1:]:
        v=re.findall('<td>&nbsp;(.*?)&nbsp;</td>',line)
        if len(v)<12 or v[1][3:5] not in ('01','02','03','41','42','43') or v[3]!='clear':continue
        try:t,E,b,S,B=map(float,v[7:12])
        except ValueError:continue
        if not (12<=E<=100 and .025<=abs(b)<=.22 and S<=20.5 and .1<=10**(.4*(B-S))<=1.2):continue
        num=re.search('KMT-2018-BLG-([0-9]{4})',v[0])[1]
        rows.append((num,t,E,abs(b),S,B,v[5],v[6],v[1][3:5]))
    return sorted(rows,key=lambda r:hashlib.sha256(('KMT-2018-BLG-'+r[0]).encode()).hexdigest())
if __name__=='__main__':print(len(select()),select()[:4])
