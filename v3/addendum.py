from pathlib import Path
import csv
with open('plan.csv') as f:
    a=list(csv.DictReader(f));prior={r['kic'] for r in a}|set(Path('exclude.txt').read_text().split())
with open('nasa.csv') as f,open('extra.csv','w') as stream:
    w=csv.writer(stream,lineterminator='\n');w.writerow(a[0].keys())
    for r in csv.DictReader(f):
        k=r['kepid']
        if k in prior or int(k)%499 in (11,13,17,19,23,29,31):continue
        if not (1<=float(r['koi_duration'])<3 and 7500<=float(r['koi_depth'])<15000):continue
        w.writerow([k,r['kepoi_name'],'additional',r['kepler_name'],*(r['koi_'+q] for q in ['period','time0bk','duration','depth','impact','ror']),'short','near'])
