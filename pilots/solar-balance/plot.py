"""Two diagnostics drawn from derived tables only."""
import csv
from pathlib import Path

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

res=read('residuals')
power=read('power')
navy,grey,rule,teal,rust='#142e46','#415b71','#d6e1e7','#007366','#aa431b'
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="556" viewBox="0 0 1040 556">',
   '<title>Solar wind and the search for exported power</title>',
   '<desc>Two wind corrections move the central energy residual by 37 percentage points. '
   'With added wind scatter the simulated recovery rate falls from 52 to 28 percent at 15 percent export.</desc>',
   '<rect width="1040" height="556" fill="white"/><g font-family="DejaVu Sans,sans-serif">']
def text(x,y,label,size=15,color=navy,anchor='start',weight=400):
    s.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}">{label}</text>')
def line(x,y,a,b,color=rule,width=1,dash='none'):
    s.append(f'<path d="M{x} {y} L{a} {b}" fill="none" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>')
def dot(x,y,c,r=5):
    s.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="white" stroke-width="1.5"/>')

text(30,43,'The solar wind changes the answer',28,navy,'start',700)
text(30,75,'A calibration with solar neutrinos, sunlight and planetary orbits   /   All power fractions use observed sunlight as the unit.',15,grey)
line(30,96,1010,96)
line(508,119,508,477)
text(30,135,'What the orbits leave unexplained',19,navy,'start',700)
text(30,164,'Signed residual for two wind estimates',15,grey)
text(535,135,'Would the test flag a real export?',19,navy,'start',700)
text(535,164,'Predicted fraction passing both checks',15,grey)
X=lambda v:255+680*v
for a in [-.3,-.15,0,.15,.3]:
    line(X(a),217,X(a),390,grey if a==0 else rule)
    text(X(a),413,f'{a:.0%}',14,grey,'middle')
line(X(.15),212,X(.15),390,navy,1.6,'4 4')
text(X(.15),203,'15% target',14,navy,'middle',700)
for j,(key,label) in enumerate([('OMNI','Near-Earth wind'),('Ulysses','Ulysses wind')]):
    values=[float(r['signed_export']) for r in res if r['wind']==key]
    y=259+100*j
    l,m,h=map(X,values)
    s.append(f'<rect x="{45 if j==0 else 267}" y="{y-24}" width="181" height="50" fill="white"/>')
    text(50 if j==0 else 272,y-4,label,16,navy,'start',700)
    text(50 if j==0 else 272,y+19,f'{values[1]:+.1%} at midpoint',15,grey)
    line(l,y,h,y,teal,6)
    line(l,y-9,l,y+9,teal,2)
    line(h,y-9,h,y+9,teal,2)
    dot(m,y,teal,7)
text(30,449,'Bars vary only the assumed infall rate.',15,grey)
text(30,471,'Negative residuals indicate a budget mismatch.',15,grey)
U=lambda v:593+v*1300
V=lambda v:399-181*v
for a in [0,.25,.5,.75,1]:
    line(593,V(a),983,V(a))
    text(582,V(a)+5,f'{a:.0%}',14,grey,'end')
for i in range(7):
    text(U(.05*i),420,f'{i*5}%',14,grey,'middle')
line(U(.15),211,U(.15),399,navy,1.6,'4 4')
for key,c,lab,x in [('known_wind',teal,'Known wind',556),('wind_scatter',rust,'Added wind scatter',751)]:
    line(x,190,x+25,190,c,3)
    text(x+34,195,lab,14,c,'start',700)
    points=' '.join(f"{U(float(r['export'])):.3f},{V(float(r[key])):.3f}" for r in power)
    s.append(f'<polyline points="{points}" stroke="{c}" stroke-width="3" fill="none"/>')
    p=float(next(r[key] for r in power if r['export']=='0.15'))
    dot(U(.15),V(p),c,6)
    s.append(f'<rect x="{U(.15)-82}" y="{V(p)-19}" width="70" height="21" fill="white"/>')
    text(U(.15)-14,V(p)-3,f'{p:.1%}',15,c,'end',700)
text(790,452,'True exported power',15,navy,'middle')
line(30,495,1010,495)
text(30,525,'The estimated fusion heat excess is 3.8%, below the 10.6% heat threshold in the simulation. No export is detected.',15,navy)
s.append('</g></svg>')
Path('solar.svg').write_text('\n'.join(s)+'\n')
