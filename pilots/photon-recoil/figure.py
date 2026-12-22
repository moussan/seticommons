"""Original force envelope and area requirements."""
import csv
from html import escape
from math import sqrt
from pathlib import Path

def run():
    with open('forward.csv') as f:
        rows=list(csv.DictReader(f))
    pairs=sorted(zip(rows[:7],rows[7:]),key=lambda p:-float(p[0]['forward_disks']))
    obj=next(r for r in rows if r['object']=='2010 VL65' and r['geometry']=='redirect')
    floor=float(obj['forward_disks'])
    txt=['<svg xmlns="http://www.w3.org/2000/svg" width="1150" height="610" viewBox="0 0 1150 610" role="img" aria-labelledby="title desc">',
        '<title id="title">Photon propulsion under one projected disk of area</title>',
        '<desc id="desc">Two objects require more than a disk with perfect redirection. A third, 2010 VL65, also exceeds a disk for a flat mirror.</desc>',
        '<rect width="1150" height="610" fill="#fafaf6"/>']
    ink='#1c3044'
    grey='#40566a'
    blue='#196493'
    green='#036759'
    red='#ae3a22'
    def label(x,y,s,size=16,c=ink,b=False,anchor='start'):
        txt.append(f'<text x="{x:.2f}" y="{y:.2f}" font-family="DejaVu Sans, sans-serif" font-size="{size}" fill="{c}" font-weight="{700 if b else 400}" text-anchor="{anchor}">{escape(s)}</text>')
    def line(x,y,u,v,c,w=1,d='none'):
        txt.append(f'<path d="M{x:.3f},{y:.3f} L{u:.3f},{v:.3f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
    label(32,44,'How much sunlight would the measured motion require?',29,ink,True)
    label(32,79,'One disk has the projected area of the reference sphere. Both devices carry the same reference mass.',17,grey)
    line(32,101,1116,101,'#c0cfce')
    label(32,143,'Smallest area allowed by the fits',20,ink,True)
    label(32,181,'Ideal redirection',16,blue,True)
    label(225,181,'Flat mirror',16,green,True)
    def x(v):return 162+84*v
    for i in [0,1,2,3,4]:
        line(x(i),205,x(i),515,'#c7d0d2' if i!=1 else red,1.5,'5 4' if i==1 else 'none')
        label(x(i),540,str(i),15,red if i==1 else grey,i==1,'middle')
    for j,(a,b) in enumerate(pairs):
        y=228+j*44
        label(30,y+4,a['object'],16,ink,a['object']=='2010 VL65')
        for row,c,off in [(a,blue,-8),(b,green,8)]:
            val=float(row['forward_disks'])
            line(x(0),y+off,x(val),y+off,c,8)
            if val<.84 and val>.56:txt.append(f'<rect x="{x(val)+5:.2f}" y="{y+off-7}" width="37" height="14" fill="#fafaf6"/>')
            label(x(val)+7+(9 if .84<val<1.01 else 0),y+off+5,f'{val:.2f}',13,c,True)
    label(330,578,'Required area in disks',16,grey,False,'middle')
    line(588,132,588,580,'#c0cfce')
    label(624,143,'2010 VL65 tests the mirror geometry',20,ink,True)
    label(624,180,'Maximum sideways force for a one-disk device',16,grey)
    def X(v):return 671+204*v
    def Y(v):return 491-204*v
    for mirror,c,fill in [(False,blue,'#d1e8f5'),(True,green,'#b9e5d8')]:
        pts=[]
        for i in range(501):
            r=i/250
            u=sqrt(max(0.,(2*r*r)**(2/3)-r*r if mirror else r*(2-r)))
            pts.append(f'{X(r):.3f},{Y(u):.3f}')
        txt.append(f'<polyline points="{" ".join(pts)}" stroke="{c}" stroke-width="2.4" fill="{fill}"/>')
    line(X(0),Y(floor),X(2),Y(floor),red,2,'6 4')
    label(X(1),232,'Minimum sideways demand',16,red,True,'middle')
    label(X(1),255,f'{floor:.3f} × incident momentum rate',16,red,False,'middle')
    line(X(.33),266,X(.33),Y(floor),red)
    label(X(1.15),385,'Flat mirror',16,green,True,'middle')
    label(X(1.15),408,'up to 0.770',16,green,False,'middle')
    label(X(1),459,'Ideal redirection reaches 1.000',15,blue,True,'middle')
    line(X(.64),443,X(.64),Y(.933),blue,1.2)
    line(X(0),Y(0),X(2),Y(0),ink)
    line(X(0),Y(0),X(0),Y(1.07),ink)
    for v in [0,.5,1,1.5,2]:
        label(X(v),518,f'{v:g}',15,grey,False,'middle')
        if v<=1:label(X(0)-9,Y(v)+5,f'{v:g}',15,grey,False,'end')
    label(X(1),552,'Outward radial force',16,ink,True,'middle')
    label(X(1),580,'Both axes use the incident momentum rate.',15,grey,False,'middle')
    Path('area.svg').write_text('\n'.join(txt+['</svg>','']),encoding='utf-8')
if __name__=='__main__':
    run()
