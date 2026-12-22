"""Independent symbol-center extraction and probability checks."""
import csv
import numpy as np
from scipy.stats import norm
import pymupdf
from extract import BANDS,save,read

def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

def main():
    read() # Verify source hash before second pass
    with pymupdf.open('paper.pdf') as pdf:
        d=pdf[19].get_drawings()
    X=np.polyfit([d[i]['rect'].x0 for i in range(1,8)],np.arange(5,36,5),1)
    Y=np.polyfit([d[i]['rect'].y0 for i in range(83,88)],np.linspace(.6,1.4,5),1)
    out=[]
    for visit,a,b in [('1.2',584,824),('1.7',100,342)]:
        # First stroke is a horizontal segment through each symbol.
        x,y=np.array([[(u[1].x+u[2].x)/2,u[1].y]
                     for mark in d[a:b] for u in mark['items'][:1]]).T
        w=np.polyval(X,x)
        r=np.polyval(Y,y)
        for l,h in BANDS:
            y0=r[(w>=l)&(w<=h)]
            t=next(row for row in rows('bands') if row['visit']==visit and int(row['low_um'])==l)
            diff=y0.mean()-float(t['mean'])
            assert len(y0)==int(t['n']) and abs(diff)<.0001
            out.append(dict(visit=visit,low_um=l,symbol_mean=y0.mean(),difference=diff))
    save('audit',out)
    for row in rows('trials'):
        if row['noise']!='coherent_by_band' or row['rule']!='coherent_rotation':continue
        s=np.array([float(b['log_se']) for b in rows('bands')
                    if b['model']=='coherent' and b['visit']=='1.2'])
        rot=max(float(t['log_fade']) for t in rows('trials'))
        z=(np.log(.98/float(row['intrinsic_ratio']))+float(row['log_fade'])-rot)/s-norm.ppf(1-.05/3)
        p=1-np.prod(norm.sf(z))
        assert abs(p-float(row['rate']))<5*np.sqrt(p*(1-p)/int(row['n']))+.00005
    print('band and sensitivity checks passed')
    for shared in [True,False]:
        # Desired 90% probability of at least one rejection for a 10% drop
        # with no actual rotation drift and equal noise in three bands.
        z=norm.isf(.05/3)+norm.ppf(.90 if shared else 1-.10**(1/3))
        print('shared' if shared else 'independent', (np.log(.98/.90)-rot)/z)

if __name__=='__main__':main()
