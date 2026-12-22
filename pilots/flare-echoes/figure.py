"""Original plot of scan scores and injected-copy recovery."""
from html import escape
from pathlib import Path
import csv

def table(n):
    with open(n+'.csv') as f:
        return list(csv.DictReader(f))

def run():
    scan=table('scan')
    recovery=table('recovery')
    ink='#162f46'
    gray='#465e6d'
    green='#006958'
    orange='#ad4414'
    blue='#345ea2'
    img=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 620" width="1120" height="620" role="img" aria-labelledby="title desc">',
         '<title id="title">AU Mic flare echo search</title>',
         '<desc id="desc">Both reductions peak at 40 minutes. Only aperture flux passes its scan threshold. Recovery at 20 percent falls from 92 to 45 percent with timing jitter.</desc>',
         '<rect width="1120" height="620" fill="#fafaf6"/>']
    def text(x,y,s,size=16,c=ink,b=False,align='start'):
        img.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{c}" font-weight="{700 if b else 400}" font-family="DejaVu Sans, sans-serif" text-anchor="{align}">{escape(s)}</text>')
    def line(x,y,u,v,c='#cbd5d8',w=1,d='none'):
        img.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
    def dot(x,y,c,r=4):
        img.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}"/>')
    text(34,46,'AU Mic   /   A 40-minute peak fails the primary test',29,ink,True)
    text(34,83,'Seven flare candidates in TESS Sector 1. Both reductions use the same exposures.',18,gray)
    line(34,105,1086,105)
    line(570,127,570,579)
    text(34,148,'Echo score by delay',21,ink,True)
    text(34,179,'Corrected flux',16,green,True)
    text(211,179,'Aperture flux',16,orange,True)
    X=lambda v:83+7.37*(v-30)
    Y=lambda v:407-98*v
    for v in [-1,0,1,2]:
        line(X(30),Y(v),X(90),Y(v),gray if v==0 else '#cad3d4')
        text(69,Y(v)+5,str(v),15,gray,False,'end')
    for v in range(30,91,10):
        text(X(v),530,str(v),15,gray,False,'middle')
    line(X(40),Y(2),X(40),Y(-1),gray,1,'3 5')
    for col,color,r in [('aperture_median',orange,1),('median_score',green,0)]:
        points=[(X(int(row['lag_minutes'])),Y(float(row[col]))) for row in scan]
        for (x,y),(u,v) in zip(points,points[1:]):
            line(x,y,u,v,color,2.4)
        q=Y(float(table('checks')[r]['q99']))
        line(X(30),q,X(90),q,color,1.6,'6 5')
        dot(*points[5],color,5)
    text(303,559,'Delay in minutes',16,ink,True,'middle')
    text(34,593,'Dashed lines mark the 99th percentiles of null scans.',15,gray)
    text(603,148,'Recovery of simulated copies',21,ink,True)
    for x,c,s in [(603,green,'Fixed'),(705,blue,'Two missing'),(885,orange,'Timing jitter')]:
        text(x,179,s,16,c,True)
    X=lambda v:680+770*v
    Y=lambda v:505-294*v
    for v in [0,.25,.5,.75,1]:
        line(X(0),Y(v),X(.5),Y(v))
        text(668,Y(v)+5,f'{v:.0%}',15,gray,False,'end')
    for i in range(6):
        text(X(i/10),530,f'{10*i}%',15,gray,False,'middle')
    for mode,c in [('fixed',green),('partial',blue),('jitter',orange)]:
        points=[(X(float(r['fraction'])),Y(float(r['recovery']))) for r in recovery if r['mode']==mode]
        for (x,y),(u,v) in zip(points,points[1:]):
            line(x,y,u,v,c,2.5)
        for x,y in points:dot(x,y,c)
    text(866,559,'Injected fraction of flare excess',16,ink,True,'middle')
    text(603,593,'Recovery requires a significant peak within 2 min.',15,gray)
    Path('echo.svg').write_text('\n'.join(img+['</svg>','']),encoding='utf-8')
if __name__=='__main__':
    run()
