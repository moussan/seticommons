"""Illustrate two ways a beam can evade the steady reference bound."""
import csv,math
from pathlib import Path

def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

ink,muted,grid,sea,rust,blue='#132e46','#476077','#d6e0e8','#00766c','#b23e17','#3759a0'
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="555" viewBox="0 0 1100 555" role="img">',
   '<title>Photon requirements and persistence of previous ionization</title>',
   '<rect width="1100" height="555" fill="white"/>','<g font-family="DejaVu Sans, sans-serif">']
def lab(x,y,v,n=15,c=ink,b=0,a='start'):
    s.append(f'<text paint-order="stroke" stroke="white" stroke-width="3" x="{x:.2f}" y="{y:.2f}" font-size="{n}" fill="{c}" font-weight="{700 if b else 400}" text-anchor="{a}">{v}</text>')
def line(x,y,u,v,c=grid,w=1,d='none'):
    s.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
def dot(x,y,c):
    s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="6" fill="{c}"/>')

lab(26,40,'Does the beam have enough high-energy photons?',27,ink,1)
lab(26,71,'Hanny’s Voorwerp   /   Hydrogen and helium emission   /   15 eV and 100 eV illumination',17,muted)
line(26,92,1074,92)
lab(26,128,'A   Steady illumination',20,ink,1)
lab(26,154,'Minimum hard photons per 100 soft photons',16,muted)
lab(580,128,'B   After a brighter helium source fades',20,ink,1)
lab(580,154,'Illustrative He II / Hβ ratio at 10 electrons per cm³',16,muted)
line(551,111,551,490)
X=lambda f:78+429*f
Y=lambda n:425-10.5*n
for p in range(0,21,5):
    line(X(0),Y(p),X(1),Y(p))
    lab(66,Y(p)+5,str(p),15,muted,0,'end')
for i in range(6):
    x=X(i/5)
    line(x,Y(0),x,Y(22))
    lab(x,449,str(i*20)+'%',15,muted,0,'middle')
ref=rows('bounds')[0]
m=float(ref['He_per_H'])*100
lo=float(ref['one_sided_lower'])*100
line(X(0),Y(10),X(1),Y(10),rust,2,'6 4')
line(X(0),Y(0),X(1),Y(lo),blue,2.5,'6 4')
line(X(0),Y(0),X(1),Y(m),sea,3.5)
dot(X(.8),Y(.8*m),sea)
lab(X(.8)-10,Y(.8*m)-12,f'{.8*m:.1f} needed',16,sea,1,'end')
lab(X(.99),Y(10)-10,'10 supplied',15,rust,1,'end')
lab(292,480,'Soft photons that ionize hydrogen',16,ink,1,'middle')
line(65,180,95,180,sea,3)
lab(103,185,'Measured ratio',15,sea,1)
line(277,180,311,180,blue,2.5,'6 4')
lab(318,185,'95% lower limit',15,blue,1)
X=lambda t:635+416*t/10000
Y=lambda r:425-550*(r-.2)
rec=next(r for r in rows('echo') if r['ne_cm3']=='10' and r['initial_ratio']=='0.6' and r['target_ratio']=='0.4')
tau=float(rec['tau_years'])
end=float(rec['steady_ratio'])
age=float(rec['years_after_switch'])
for i in range(2,7):
    line(X(0),Y(i/10),X(10000),Y(i/10))
    lab(625,Y(i/10)+5,f'{i/10:.1f}',15,muted,0,'end')
for t in range(0,10001,2000):
    line(X(t),Y(.2),X(t),Y(.6))
    lab(X(t),449,f'{t:,}',14,muted,0,'middle')
line(X(0),Y(.4),X(10000),Y(.4),rust,2,'6 4')
line(X(0),Y(end),X(10000),Y(end),blue,2,'6 4')
def curve(t):return Y(end+(.6-end)*math.exp(-t/tau))
pts=' '.join(f'{X(t):.2f},{curve(t):.2f}' for t in range(0,10001,50))
s.append(f'<polyline points="{pts}" fill="none" stroke="{sea}" stroke-width="3.5"/>')
dot(X(age),Y(.4),sea)
lab(X(age)+15,Y(.4)-14,f'Observed ratio at {age:,.0f} years',15,rust,1)
lab(1048,Y(end)+19,'New steady ratio 0.241',15,blue,1,'end')
lab(843,480,'Years since change at the gas',16,ink,1,'middle')
line(26,501,1074,501)
lab(26,532,'Panel A assumes every hard photon ionizes He⁺. Panel B holds Hβ fixed. The transition time is a model example.',16,muted)
Path('beam.svg').write_text('\n'.join(s+['</g></svg>','']))
