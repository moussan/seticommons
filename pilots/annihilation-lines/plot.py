"""Draw only derived scores, recovery fractions and thresholds."""
import csv
from html import escape
from pathlib import Path

def read(name):
    with open(name+'.csv') as stream:
        return list(csv.DictReader(stream))

scan=read('scan')
tests=read('injections')
threshold=float(read('null')[0]['critical'])
blue,red,muted,ink='#065f78','#a23f28','#405971','#152e46'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="545" viewBox="0 0 1060 545" role="img" aria-labelledby="title desc">',
     '<title id="title">Testing for paired gamma-ray lines around 511 keV</title>',
     '<desc id="desc">All scores stay below the scan threshold. A simulated pair carrying ten percent of central contrast is recovered in about half the trials for independent errors and about a fifth with correlated errors.</desc>',
     '<rect width="1060" height="545" fill="#fcfaf6"/>','<g font-family="DejaVu Sans, sans-serif">']
def label(x,y,t,size=16,c=ink,bold=400,anchor='start'):
    out.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{bold}" fill="{c}" text-anchor="{anchor}">{escape(t)}</text>')
def line(x,y,a,b,c='#d0d7dc',w=1,dash='none'):
    out.append(f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def path(points,c):
    coords=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
    out.append(f'<polyline points="{coords}" fill="none" stroke="{c}" stroke-width="3.3"/>')
def dot(x,y,c):
    out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5.8" fill="{c}" stroke="white" stroke-width="1.5"/>')
label(32,44,'Two lines around 511 keV  /  Galactic bulge',30,ink,700)
label(33,79,'INTEGRAL / SPI    •    49 trial speeds    •    Equal received line areas    •    2.2 keV width',17,muted)
line(32,104,1028,104)
label(33,144,'No pair cleared the threshold',21,ink,700)
label(33,173,'Signed score in standard errors',16,muted)
label(570,144,'Would the test find a real pair?',21,ink,700)
label(570,173,'Fraction of simulations passing the scan',16,muted)
def x(b):return 67+430*(b-.018)/.012
def y(z):return 318-34*z
for n in [-3,-2,-1,0,1,2,3]:
    line(67,y(n),497,y(n),'#88969f' if n==0 else '#d0d7dc')
    label(53,y(n)+5,str(n),14,muted,400,'end')
for t in [1.8,2.1,2.4,2.7,3.0]:
    label(x(t/100),448,f'{t:.1f}%',14,muted,400,'middle')
line(67,y(threshold),497,y(threshold),red,2,'5 4')
label(72,204,'1% scan threshold',15,red,700)
path([(x(float(r['beta'])),y(float(r['z']))) for r in scan],blue)
for r in [scan[8],max(scan,key=lambda r:float(r['z']))]:
    xx,yy=x(float(r['beta'])),y(float(r['z']))
    dot(xx,yy,blue)
    label(xx+11 if xx<300 else xx-8,yy-13,f"{float(r['z']):+.2f}",15,blue,700,'start' if xx<300 else 'end')
label(280,480,'Trial speed as a percentage of light speed',15,ink,400,'middle')
line(535,128,535,486)
for t in range(0,101,25):
    v=420-1.86*t
    label(608,v+6,str(t)+'%',14,muted,400,'end')
    line(622,v,1011,v)
for n in range(0,21,5):
    label(622+19.45*n,448,str(n)+'%',14,muted,400,'middle')
for i,(rho,color,tag) in enumerate([(0,blue,'Independent'),(.4,red,'Correlated, ρ = 0.4')]):
    rows=[r for r in tests if float(r['rho'])==rho and float(r['blue_over_red'])==1 and
          float(r['width'])==2.2 and float(r['beta'])==.02]
    assert len(rows)==5
    pts=[(622+1945*float(r['injected_ratio']),420-186*int(r['passed'])/int(r['trials'])) for r in rows]
    path(pts,color)
    for a,b in pts:dot(a,b,color)
    start=609+183*i
    line(start,204,start+24,204,color,3)
    label(start+33,209,tag,15,color,700)
label(815,480,'Injected pair area / measured central contrast',15,ink,400,'middle')
label(33,521,'The recovery test fixes the true speed at 2% of light speed and recalibrates the threshold for each noise model.',15,muted)
out.append('</g></svg>')
Path('scores.svg').write_text('\n'.join(out)+'\n')
