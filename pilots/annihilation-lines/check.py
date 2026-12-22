"""Independent fit from the error-bar endpoints using direct least squares."""
from pathlib import Path
import math
import csv
import numpy as np
import pymupdf
from hashlib import sha256
from spectrum import HASH

assert sha256(Path('spi.pdf').read_bytes()).hexdigest()==HASH
with pymupdf.open('spi.pdf') as paper:
    rects=[d['rect'] for d in paper[5].get_drawings() if d['rect'].x1<273 and
           120<d['rect'].y0<230 and d['rect'].x0>85 and d['rect'].width==0 and 7<d['rect'].height<16
           and d['color']==(0.,0.,0.) and len(d['items'])==1]
rects.sort(key=lambda r:r.x0)
assert len(rects)==80
# Work entirely in PDF points. Read zero from the labelled axis.
flux=np.array([209.1084-(r.y0+r.y1)*.5 for r in rects])
err=np.array([r.height/2 for r in rects])
central=sum(flux[34:50])-2*(sum(flux[30:34])+sum(flux[50:54]))
indices=list(range(30))+list(range(54,80))
used=flux[indices]
sigma=err[indices]
with open('scan.csv') as file:
    rows=list(csv.DictReader(file))
assert len(rows)==49
deltas=[]
for record in rows:
    speed=float(record['beta'])
    d=math.exp(math.atanh(speed))
    centers=(511/d,511*d)
    def integral(i):
        a=490+.5*i
        f=2*math.sqrt(math.log(2))/2.2
        return .25*sum(math.erf((a+.5-e)*f)-math.erf((a-e)*f) for e in centers)
    design=np.array([[integral(i),i<30,i*(i<30),i>=54,(i-54)*(i>=54)]
                     for i in indices])/sigma[:,None]
    coeff=np.linalg.lstsq(design,used/sigma,rcond=None)[0]
    se=math.sqrt(np.linalg.inv(design.T@design)[0,0])
    deltas.append(abs(coeff[0]/se-float(record['z'])))
    assert abs(coeff[0]/central-float(record['signed_ratio']))<.0003
assert max(deltas)<.01
print('Maximum Z discrepancy from rounded PDF endpoints',max(deltas))
with open('null.csv') as file:
    for r in csv.DictReader(file):
        assert abs((int(r['exceed'])+1)/(int(r['n'])+1)-float(r['scan_p']))<1.e-9
print('All 49 fits and three Monte Carlo p-value calculations checked.')
