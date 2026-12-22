"""Derive sufficient statistics from two public papers. No PDFs are distributed."""
import csv
import re
import subprocess
import tempfile
from pathlib import Path
from urllib.request import urlopen
from math import sqrt, fsum
from hashlib import sha256

def paper(url, sha):
    with urlopen(url, timeout=40) as stream:
        data = stream.read(1000000)
    if sha256(data).hexdigest() != sha:
        raise ValueError("Source file changed, verify version before proceeding")
    with tempfile.TemporaryDirectory() as temp:
        p = Path(temp)/'source.pdf'
        p.write_bytes(data)
        return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)

def extract(a,l):
    assert '0.2% ± 0.7%' in l and 'of 4 m' in l and '10.6' in l
    assert re.search(r'12 µm\s+1.2 ± 5%\s+IRAS',a)
    assert '3.202 ± 0.005 mas' in a and '9550 K' in a
    assert re.search(r'2.12 µm\s+1.29 ± 0.19%',a)
    dates = []
    loads = []
    for line in a.splitlines():
        cols = line.split()
        if cols and cols[0].startswith('2005/06/'):
            date = cols.pop(0)
            dates.append(date)
        if not dates or len(cols)<6 or not re.fullmatch(r'\d\d:\d\d',cols[0]):
            continue
        if cols[4]!='±' or not cols[1].startswith('33.'):
            continue
        baseline = float(cols[1])
        v = sqrt(float(cols[3])/100)
        sd = float(cols[5])/200/v
        load = {}
        for start in [6,9]:
            name = cols[start]
            load[name] = load.get(name,0.) + float(cols[start+1])*float(cols[start+2])/(200*v)
        assert sum(x*x for x in load.values())<=sd**2
        loads.append(load)
        yield date,baseline,v,sd
    assert len(loads)==12
    extract.loads = loads

if __name__ == '__main__':
    a = paper('https://www.chara.gsu.edu/files/papers/2006_Absil_AA_452_237.pdf',
              '5d378797b2b9a9d740cf284fcdeb353847c02fa7d0aeb05d69f338b9efc0a348')
    l = paper('https://arxiv.org/pdf/astro-ph/0406587',
              'd1450487f1a69f6ffda1cd15c67283746670616205d16b4c235a9c1f4a73fbe3')
    rows = list(extract(a,l))
    assert len(rows)==12 and len(set(r[0] for r in rows))==3
    norm = fsum(1/s**2 for d,b,v,s in rows)
    mean = fsum(v/s**2 for d,b,v,s in rows)/norm
    days = sorted({r[0] for r in rows})
    terms = [fsum(1/s for d,b,v,s in rows if d==day)/norm for day in days]
    values = [mean,1/sqrt(norm),sqrt(fsum(x*x for x in terms)),fsum(terms)]
    # First-order shared diameter terms. Keep original weights and diagonal.
    extra = 0.
    for i,li in enumerate(extract.loads):
        for j,lj in enumerate(extract.loads):
            if i==j:
                continue
            cov = sum(val*lj.get(name,0.) for name,val in li.items())
            extra += cov/(norm*rows[i][3]*rows[j][3])**2
    values.append(sqrt(1/norm+extra))
    with open('summary.csv' ,'w',newline='') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow(['mean_amplitude','diagonal','night','shared','calibrators'])
        w.writerow([f'{v:.13g}' for v in values])
    with open('weights.csv','w',newline='') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow(['baseline_m','normalized_weight'])
        for b in sorted(set(r[1] for r in rows)):
            weight = fsum(1/s**2 for _,t,v,s in rows if t==b)/norm
            w.writerow([b,f'{weight:.13g}'])
    print('Verified source values and reduced 12 squared visibilities.')
