"""Extract the ten paired fits locally. No article files are distributed."""
from pathlib import Path
from urllib.request import urlopen
from hashlib import sha256
import csv
import re
import pymupdf
from typing import NamedTuple

URL='https://arxiv.org/pdf/2205.01623v2'
DIGEST='596400f3e84318fe9256acc66e3cd5433c72fb12eb5f6375d87c1d3be194fb98'

class Fit(NamedTuple):
    planet:str
    method:str
    d2:float
    s2:float
    d1:float
    s1:float

def article():
    path=Path('survey.pdf')
    if not path.exists():
        with urlopen(URL,timeout=45) as src:
            body=src.read(10000000)
        if sha256(body).hexdigest()!=DIGEST:
            raise ValueError("Check paper version")
        with path.open("xb") as f:
            f.write(body)
    if sha256(path.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError("Unexpected paper")
    return path

def read():
    with pymupdf.open(article()) as doc:
        page=doc[14].get_text()
    rows=page.split("Table 6. Measured")[1].split("D2/D1 Ratio")[-1].strip().splitlines()
    fits=[]
    for i in range(0,70,7):
        name=rows[i]
        assert name.endswith('b')
        for method,offset in [('weighted',1),('unweighted',4)]:
            values=[]
            for line in rows[i+offset:i+offset+2]:
                m=re.fullmatch(r'−(\d+\.\d\d) ± (\d+\.\d\d)',line)
                values.extend(map(float,m.groups()))
            d2,s2,d1,s1=values
            # Printed ratios use unrounded inputs. Check interval compatibility.
            r=float(rows[i+offset+2].split()[0])
            assert (d2-.005)/(d1+.005)<=r+.005 and (d2+.005)/(d1-.005)>=r-.005
            fits.append(Fit(name,method,*values))
    assert len(fits)==20 and len({p.planet for p in fits})==10
    return fits

def save(stem,rows):
    with open(stem+'.csv','w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.10g') if isinstance(v,float) else v
                             for k,v in row.items()})
