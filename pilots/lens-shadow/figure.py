"""Draw our own lens-plane map and tilt test from the derived tables."""
import csv
from pathlib import Path

def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

ink,soft,rule,sea,rust='#112e45','#456277','#d4e0e6','#006d68','#ad3c1a'
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="560" viewBox="0 0 1100 560" role="img">',
   '<title>Four Hubble sightlines cross a face-on opaque disk around LAWD 37</title>',
   '<rect width="1100" height="560" fill="#ffffff"/>',
   '<g font-family="DejaVu Sans, sans-serif">']
def label(x,y,txt,size=16,color=ink,bold=0,anchor="start"):
    s.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}">{txt}</text>')
def line(x,y,u,v,c=rule,w=1,dash='none'):
    s.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def dot(x,y,r,fill,c='none',w=1):
    s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill}" stroke="{c}" stroke-width="{w}"/>')

label(32,38,'When would a 3 au disk hide the background star?',27,ink,1)
label(32,69,'LAWD 37   /   Hubble F814W   /   2019–20',17,soft)
line(32,88,1068,88)
label(32,123,'A   Face-on view',20,ink,1)
label(576,123,'B   What changes as the disk tilts?',20,ink,1)
label(32,150,'Epoch numbers mark the detected rays.',16,soft)
label(576,150,'Share of sky position angles ruled out at each tilt',16,soft)
line(533,109,533,495)
x0,y0,h=257,339,44
dot(x0,y0,3*h,'#fff0e6',rust,2)
for j in range(-3,4):
    line(x0+j*h,y0-3.7*h,x0+j*h,y0+3*h,rule)
    line(x0-4*h,y0+j*h,x0+4*h,y0+j*h,rule)
    if j%2==0:
        label(x0+j*h,y0+3*h+22,str(j),15,soft,0,'middle')
        label(x0-4*h-12,y0-j*h+5,str(j),15,soft,0,'end')
label(82,194,'N (au)',14,soft)
label(434,492,'W (au)',14,soft,0,'end')
dot(x0,y0,.1*h,'white',ink,1.5)
label(x0,y0+30,'LAWD 37',15,ink,1,'middle')
label(x0,y0+95,'3 au',17,rust,1,'middle')
offset={2:(-18,3),3:(-15,-9),5:(-13,23),6:(15,12),7:(14,-8),8:(17,6)}
for row in read('sightlines'):
    j=int(row['epoch'])
    if j not in offset:continue
    x=x0+h*float(row['west_au'])
    y=y0-h*float(row['north_au'])
    c=rust if float(row['distance_au'])<3 else sea
    dot(x,y,6.5,c,'white',1.5)
    dx,dy=offset[j]
    label(x+dx,y+dy,str(j),17,c,1,'middle')

X=lambda a:635+4.6*a
Y=lambda f:455-250*f
for k in range(5):
    y=Y(k/4)
    line(X(0),y,X(90),y)
    label(X(0)-12,y+5,str(25*k)+'%',15,soft,0,'end')
for k in range(0,91,15):
    x=X(k)
    line(x,Y(0),x,Y(1))
    label(x,Y(0)+23,str(k)+'°',15,soft,0,'middle')
label(X(45),502,'Inclination from face-on',15,soft,0,'middle')
tilt=read('tilt')
for key,c,dash,x,title in [('two_hits',sea,'8 5',833,'Two or more'),('excluded',rust,'none',635,'One or more')]:
    pts=' '.join(f'{X(int(row["inclination_deg"])):.1f},{Y(float(row[key])):.2f}' for row in tilt)
    s.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="4" stroke-dasharray="{dash}"/>')
    line(x,177,x+33,177,c,4,dash)
    label(x+41,182,title,15,c,1)
x=X(60)
y=Y(float(tilt[60]['excluded']))
dot(x,y,5,rust)
line(x-40,y,x-7,y,rust,1.5)
label(x-46,y+5,f"{float(tilt[60]['excluded']):.1%} at 60°",16,rust,1,'end')
line(32,514,1068,514)
label(32,542,'Epochs 1 and 9 lie beyond 8 au. Epoch 4 was rejected.',15,soft)
label(576,542,'Two blocked rays keep the test valid if one is lost.',15,soft)
Path('shadow.svg').write_text('\n'.join(s+['</g></svg>','']))
