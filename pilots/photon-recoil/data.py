"""Read only the seven rows on page 20 of the fixed article."""
from pathlib import Path
import csv, hashlib, re
from urllib.request import urlopen
import numpy as np
import pymupdf

URL='https://arxiv.org/pdf/2212.08115v2'
SHA='58f0ba8fbd261a495c3aef41f691e4af57a273e38a5c628c4d52a30837a7bb7a'

def article():
    f=Path('dark.pdf')
    if not f.exists():
        with urlopen(URL,timeout=45) as src:
            raw=src.read(3000000)
        if hashlib.sha256(raw).hexdigest()!=SHA:
            raise ValueError("Check source PDF")
        with f.open('xb') as dest:
            dest.write(raw)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=SHA:
        raise ValueError('Unexpected version')
    return f

def read():
    with pymupdf.open(article()) as doc:
        page=doc[19].get_text()
    assert 'Table 1.' in page and '10−10 au d−2' in page
    text=' '.join(page.split('molec s−1]')[1].split('NOTES:')[0].split())
    items=re.split(r'(\d{4} [A-Z]{2}\d*) ',text)
    assert len(items)==15
    names=items[1::2]
    radii=[]
    values=[]
    for row in items[2::2]:
        radii.append(float(row.split()[5].split('-')[0]))
        pairs=re.findall(r'(-?\d+\.\d+)\s*±\s*(\d+\.\d+)',row)
        assert len(pairs)==3
        values.append(pairs)
    vals=np.array(values,dtype=float)
    half=np.array([[[.5*10.**(-len(s.split('.')[1])) for s in pair]
                    for pair in item] for item in values])
    return names,np.array(radii),vals[:,:,0],vals[:,:,1],half[:,:,0],half[:,:,1]

def save(stem,rows):
    with open(stem+'.csv','w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,'.11g') if isinstance(v,(float,np.floating)) else v
                        for k,v in row.items()})
