"""Redraw the two key results using only the numerical output tables."""
import csv
from pathlib import Path

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

scan, vis = read('scan'), read('sensitivity')
ink, muted, rule = '#152e46', '#455d72', '#d6dfe7'
fits = [('K17', '#006e73', '2017 vector'), ('A21','#a94412','2021 orbit')]
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1020 514" width="1020" height="514" role="img">',
       '<title>Proxima under sustained differential acceleration</title>',
       '<desc>Confinement depends on thrust direction. At the target, just over a tenth of escaping simulated snapshots exceed projected escape speed.</desc>',
       '<rect width="1020" height="514" fill="white"/>',
       '<g font-family="DejaVu Sans, sans-serif">']
add = svg.append
def text(x,y,s,size=15,c=ink,anchor='start',bold=400):
    add(f'<text x="{x}" y="{y}" font-size="{size}" fill="{c}" text-anchor="{anchor}" font-weight="{bold}">{s}</text>')
def line(x,y,X,Y,c=rule,w=1,dash='none'):
    add(f'<path d="M{x} {y} L{X} {Y}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')

text(30,42,'Would Proxima stay with an accelerating Alpha Centauri?',26,bold=700)
text(30,72,'Two fits to one system   /   Constant thrust on the inner pair   /   No thrust on Proxima',16,muted)
line(30,93,990,93)
text(30,128,'Directions that keep Proxima confined',18,bold=700)
text(601,128,'Escaping snapshots flagged',18,bold=700)
text(601,155,'At the marked acceleration, over 1 million years',15,muted)
line(574,113,574,433)
X = lambda a: 85 + a*65
Y = lambda p: 393 - p*200
for p in (0,.25,.5,.75,1):
    line(85,Y(p),540,Y(p),rule if p!=.5 else muted,1,'4 4' if p==.5 else 'none')
    text(73,Y(p)+5,f'{p:.0%}',14,muted,'end')
for a in range(8):
    text(X(a),416,a,14,muted,'middle')
line(X(3),181,X(3),393,muted,1.5,'5 4')
text(X(3),174,'Test',14,muted,'middle')
text(311,445,'Differential acceleration  (10⁻¹¹ m/s²)',16,ink,'middle')
for j,(fit,color,label) in enumerate(fits):
    pts = [(float(r['acceleration_m_s2'])*1e11,float(r['confined'])) for r in scan
           if r['fit']==fit and float(r['acceleration_m_s2'])<=7e-11]
    path = ' '.join(f'{X(x):.2f},{Y(y):.2f}' for x,y in pts)
    dash = 'none' if j==0 else '7 3'
    add(f'<polyline fill="none" stroke="{color}" stroke-width="3.5" stroke-dasharray="{dash}" points="{path}"/>')
    y = next(y for x,y in pts if abs(x-3)<1e-6)
    add(f'<circle cx="{X(3)}" cy="{Y(y):.2f}" r="5" stroke="white" fill="{color}"/>')
    dx = 85+j*270
    line(dx,151,dx+28,151,color,3.5,dash)
    text(dx+36,156,label,15,color,bold=700)
    v = next(row for row in vis if row['fit']==fit and row['confined']=='0')
    for i,key in enumerate(['fraction_3d','fraction_projected']):
        y0 = 218+i*121+j*37
        if j==0:
            text(601,y0-15,['Full space velocity','Sky projection only'][i],16,bold=700)
        p = float(v[key])
        text(601,y0+17,fit,15,color,bold=700)
        add(f'<rect x="650" y="{y0}" width="{p*1100:.2f}" height="20" fill="{color}"/>')
        text(661+p*1100,y0+16,f'{p:.1%}',15,color,bold=700)
text(601,434,'Each bar uses the same 0–25% scale.',14,muted)
line(30,462,990,462)
text(30,490,'K17   Kervella et al. (2017)      A21   Akeson et al. (2021)      •      Model predictions from published measurements',14,muted)
add('</g></svg>')
Path('proxima.svg').write_text('\n'.join(svg)+'\n')
