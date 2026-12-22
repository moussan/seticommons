"""Draw new figures from the derived bounds alone."""
import csv
from pathlib import Path

def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

ink,sub,grid,teal,red,blue='#132e46','#476077','#d6e0e8','#00766c','#b23e17','#3759a0'
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="550" viewBox="0 0 1100 550" role="img">',
   '<title>Only one tested radar window could contain 45 percent of the same-sense echo</title>',
   '<rect width="1100" height="550" fill="white"/>','<g font-family="DejaVu Sans, sans-serif">']
def lab(x,y,v,n=15,c=ink,b=0,a='start'):
    s.append(f'<text paint-order="stroke" stroke="white" stroke-width="3" x="{x:.2f}" y="{y:.2f}" font-size="{n}" fill="{c}" font-weight="{700 if b else 400}" text-anchor="{a}">{v}</text>')
def line(x,y,u,v,c=grid,w=1,d='none'):
    s.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
def dot(x,y,r,c):
    s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}"/>')

lab(26,40,'How much of the radar echo could fit into three channels?',27,ink,1)
lab(26,72,'2003 SD220   /   Canberra to ATCA   /   20–23 December 2018   /   Same-sense circular polarization',17,sub)
line(26,93,1074,93)
lab(26,129,'A   Maximum share by window position',19,ink,1)
lab(26,155,'A reflector supplying half the echo needs at least 45% here.',15,sub)
lab(643,129,'B   Sensitivity to uncertainty',19,ink,1)
lab(643,155,'Largest allowed share anywhere in each core',15,sub)
line(620,109,620,470)
X=lambda k:325+17.5*k
Y=lambda r:424-r*430
colors=[teal,blue,ink]
for p in [0,.1,.2,.3,.4,.5]:
    line(X(-14),Y(p),X(14),Y(p))
    lab(67,Y(p)+5,f'{p:.0%}',14,sub,0,'end')
for k in [-12,-6,0,6,12]:
    x=X(k)
    line(x,Y(0),x,Y(.5))
    lab(x,447,f'{k/60:.1f}',14,sub,0,'middle')
line(X(-14),Y(.45),X(14),Y(.45),red,2,'6 4')
lab(X(14),Y(.45)-6,'45%',14,red,1,'end')
for j,c in enumerate(colors):
    x=75+j*174
    line(x,181,x+24,181,c,3)
    lab(x+31,186,'Track '+str(j+1),15,c,1)
    data=[r for r in rows('windows') if int(r['track'])==j+1 and r['width']=='3']
    pts=[(X(int(r['center_bin'])),Y(float(r['max_share']))) for r in data]
    for a,b in zip(pts,pts[1:]):line(*a,*b,c,2.5)
    for x,y in pts:dot(x,y,3.6,c if y>Y(.45) else red)
lab(325,473,'Doppler offset of window center (Hz)',15,sub,0,'middle')
U=lambda f:741+376*f
for f in [0,.25,.45,.75]:
    x=U(f)
    line(x,207,x,424,red if f==.45 else grid,1.5,'5 4' if f==.45 else 'none')
    lab(x,445,f'{f:.0%}',14,red if f==.45 else sub,0,'middle')
for x,color,t in [(661,ink,'Base case'),(856,sub,'Combined stress')]:
    dot(x,181,6,color)
    lab(x+13,186,t,15,color,1)
for j,c in enumerate(colors):
    y=245+70*j
    lab(644,y+5,f'Track {j+1}',16,c,1)
    values=[float(r['max_share']) for r in rows('limits') if int(r['track'])==j+1
            and r['width']=='3' and r['case'] in ['base','combined']]
    a,b=values
    line(U(a),y,U(b),y,sub,2)
    dot(U(a),y,6,ink)
    dot(U(b),y,6,sub)
    lab(U(a),y-13,f'{a:.1%}',15,ink,1,'middle')
    lab(U(b),y+24,f'{b:.1%}',15,sub,1,'middle')
lab(853,473,'Upper bound on window share',15,sub,0,'middle')
line(26,492,1074,492)
lab(26,525,'These curves show upper limits. The point above the threshold on track 3 leaves that window unresolved.',16,sub)
Path('radar.svg').write_text('\n'.join(s+['</g></svg>','']))
