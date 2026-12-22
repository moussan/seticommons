"""Draw the pilot diagnostics directly from the result tables."""
import csv
from pathlib import Path

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

contrast = read('contrast')
trials = read('injections')
cut = float(read('baseline')[0]['cutoff'])
ink, slate, teal, rust, grid = '#172e43','#465e70','#007473','#ab4421','#d5dfe5'
parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1020" height="540" viewBox="0 0 1020 540">',
       '<title>Testing a flux-balanced transit at Alpha Centauri A</title>',
       '<desc>A one percent replacement fails in the restricted channels. A fainter companion often passes as a balanced transit in simulations.</desc>',
       '<rect width="1020" height="540" fill="white"/><g font-family="DejaVu Sans,sans-serif">']
add=parts.append
def text(x,y,s,size=15,color=ink,anchor='start',weight=400):
    add(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}">{s}</text>')
def line(x,y,X,Y,c=grid,w=1,dash='none'):
    add(f'<path d="M{x} {y} L{X} {Y}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')

text(32,43,'When replacing the light still changes the image',28,ink,'start',700)
text(32,74,'Alpha Centauri A   /   VLTI PIONIER   /   28 May 2016   /   Exploratory subset of 47 measurements',16,slate)
line(32,95,988,95)
line(524,115,524,459)
text(32,136,'Best fit over all tested directions',19,ink,'start',700)
text(32,162,'Largest residual in assumed error units',15,slate)
text(550,136,'What can mimic a transit?',19,ink,'start',700)
text(550,162,'Share of trials that flag the paired signal',15,slate)
X=lambda f:76+406*f/.01
Y=lambda v:409-v*24
for n in range(0,9,2):
    line(76,Y(n),482,Y(n))
    text(65,Y(n)+5,n,14,slate,'end')
for n in range(6):
    text(X(n*.002),431,f'{n*.2:.1f}%',13,slate,'middle')
for m,c,label,x in [('1',teal,'Nominal floors',40),('2',rust,'Double floors',255)]:
    pts=[(X(float(r['flux'])),Y(float(r['best_max']))) for r in contrast
         if r['floor_multiple']==m and r['mask']=='stable' and float(r['flux'])<=.01]
    line(x,188,x+24,188,c,3)
    text(x+33,193,label,14,c,'start',700)
    coords=' '.join(f'{a:.2f},{b:.2f}' for a,b in pts)
    add(f'<polyline points="{coords}" fill="none" stroke="{c}" stroke-width="2.6"/>')
    for a,b in pts:
        add(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="4" fill="{c}"/>')
line(76,Y(cut),482,Y(cut),ink,1.4,'5 4')
text(81,Y(cut)-9,'Cutoff 3.34',13,ink)
text(278,458,'Flux blocked and replaced',15,ink,'middle')
for j,(f,label) in enumerate([('0.003','0.3% contrast'),('0.01','1.0% contrast')]):
    y=198+j*144
    text(550,y,label,16,ink,'start',700)
    for i,(mode,tag) in enumerate([('pair','Paired signal'),('companion','Companion'),('spot','Dark spot'),('star','Star alone')]):
        row=next(r for r in trials if r['flux']==f and r['truth']==mode and r['noise']=='independent' and r['floor_multiple']=='1')
        prob=int(row['reject_star_and_pair_fits'])/int(row['n'])
        c=teal if i==0 else rust
        y0=y+14+i*25
        text(550,y0+12,tag,14)
        line(678,y0+7,917,y0+7,'#edf1f4',13)
        if prob:
            line(678,y0+7,678+239*prob,y0+7,c,13)
        text(987,y0+12,f'{prob:.1%}',14,c,'end',700)
line(32,478,988,478)
text(32,504,'The full 60-measurement test also rejects the reference star. The subset removes phases near visibility minima.',14,slate)
text(32,526,'Simulations use nominal floors and independent errors. A flag requires a poor star fit and a surviving paired model.',14,slate)
add('</g></svg>')
Path('contrast.svg').write_text('\n'.join(parts)+'\n')
