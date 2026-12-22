"""Plot the independent smooth solution at 14.87 microns. Standard library only."""
from html import escape
from pathlib import Path
import csv

with open('continuous.csv') as file:
    table=list(csv.DictReader(file))
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="532" viewBox="0 0 1040 532" role="img" aria-labelledby="title description">',
     '<title id="title">Maximum fraction of incident power diverted in the blackbody model</title>',
     '<desc id="description">TRAPPIST-1 b permits 12.45 percent diversion in the nominal fit and up to 51.66 percent under stress. Planet c permits 49.65 percent and up to 76.96 percent. Ranges span three fits to shared data.</desc>',
     '<rect width="1040" height="532" fill="#f8fafb"/>',
     '<g font-family="DejaVu Sans, sans-serif" fill="#182e43">']
def label(x,y,t,size=16,weight=400,align='start',color='#182e43'):
    out.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{align}" fill="{color}">{escape(t)}</text>')
def line(x,y,x2,y2,c,w,dash='none'):
    out.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}" stroke-linecap="round"/>')
def dot(x,y,c):
    out.append(f'<circle cx="{x}" cy="{y}" r="8" fill="{c}" stroke="white" stroke-width="2"/>')
def axis(f):return round(236+730*f,2)
label(34,46,'How much starlight could a shade divert?',31,700)
label(35,79,'TRAPPIST-1  /  14.87 μm  /  Upper limits assuming blackbody emission and no extra heat',18)
dot(44,116,'#354c60')
label(62,122,'Nominal phase model',16)
line(290,116,335,116,'#697e8a',6)
label(349,122,'Range across three models of the same data',16)
label(1005,122,'Nominal model',15,700,'end')
for f in (0,.25,.50,.75):
    strong=f>=.5
    c='#874c27' if strong else '#576b7d'
    line(axis(f),166,axis(f),440,'#b08a72' if strong else '#d1dce0',1.6,'5 5' if strong else 'none')
    label(axis(f),156,f'{100*f:.0f}%',16,700,'middle',c)
line(35,301,1004,301,'#ccd9df',1)
for i,(p,c) in enumerate([('b','#09736b'),('c','#5146a3')]):
    y0=188+i*143
    label(36,y0+56,p,36,700,'start',c)
    for s,caption in enumerate(['Central inputs','One shift','Two shifts']):
        values={int(r['model']):float(r['max_diverted']) for r in table if r['planet']==p and int(r['stress'])==s}
        y=y0+43*s
        label(86,y+6,caption,16,700 if s==0 else 400)
        line(axis(min(values.values())),y,axis(max(values.values())),y,c,6)
        dot(axis(values[1]),y,c)
        label(1002,y+6,f"{values[1]:.2%}",18,700,'end',c)
line(35,452,1004,452,'#bdcdd7',1)
label(35,482,'Each shift lowers the measured brightness temperature and raises the available stellar power.',16)
label(35,508,'The shifts test sensitivity. The ranges describe model choices and carry no confidence level.',16)
out.append('</g></svg>')
Path('shade.svg').write_text('\n'.join(out)+'\n')
