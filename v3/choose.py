from pathlib import Path
import csv
def catalog(name):
    rows=[s.strip('\n').split('\t') for s in open(name+'.tsv') if s.strip() and not s.startswith('#')]
    return {(r[0].strip(),r[1].strip()):dict(zip(rows[0],map(str.strip,r))) for r in rows[3:]}
def select():
    skip=set(Path('exclude.txt').read_text().split())
    h=catalog('holczer');r=catalog('rowe');s=catalog('santerne')
    rows=[]
    for (k,o),u in h.items():
        v=r.get((k,o));w=s.get((k,o),{})
        if not v or k in skip or int(k)%499 in (11,13,17,19,23,29,31):continue
        P=float(u['Per']);dur=float(u['Dur']);dep=int(u['Depth']);b=float(v['b']);rad=float(v['Rp/R*'])
        if abs(P-float(v['P']))>.001 or float(u['SNR'])<20 or not (1<=dur<=8 and 0<rad<.3 and 0<=b<1+rad):continue
        typ=w.get('Type','unknown')
        if typ not in ('planet','unknown','?'):continue
        if o in ('188.01','195.01','217.01','889.01'):typ='planet'
        rows.append([k,o,typ,w.get('Kepler',''),P,round(float(u['T0'])+67,6),dur,dep,b,rad,'short' if dur<3 else 'long','near' if dep<15000 else 'deep'])
    assert len({r[0] for r in rows})==len(rows)
    return rows
if __name__=='__main__':
    with open('plan.csv','w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow('kic koi type kepler period epoch duration depth impact radius width band'.split());w.writerows(select())
