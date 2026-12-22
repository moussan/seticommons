"""Make the figure from the saved numerical outputs using the standard library."""
import csv
from pathlib import Path
from html import escape

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

limits={r['case']:100*float(r['upper_bound']) for r in read('limits')}
records=[r for r in read('spread') if r['step_K']=='1']
navy='#192e45'
gray='#4b6073'
blue='#096c75'
orange='#9b4822'
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="615" viewBox="0 0 1100 615" role="img" aria-labelledby="title desc">',
   '<title id="title">Vega’s cool infrared contribution and a possible new observation</title>',
   '<desc id="desc">The cool share ceiling rises from 29 percent to 90 percent with fully correlated nightly errors. A 20 metre baseline yields a much stronger predicted minimum null than 4 metres.</desc>',
   '<rect width="1100" height="615" fill="#f8fafb"/>','<g font-family="DejaVu Sans, sans-serif">']
def label(x,y,t,size=16,color=navy,weight=400,align='start'):
    s.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{align}">{escape(t)}</text>')
def line(x,y,a,b,col='#ccd6de',w=1,dash='none'):
    s.append(f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{col}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def dot(x,y,color):
    s.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{color}" stroke="white" stroke-width="1.3"/>')
label(32,46,'Vega  /  Could cool rings supply half the excess?',31,navy,700)
label(34,80,'Cool rings span 800–1,000 K. The calculation allows any mixture up to 2,400 K.',18,gray)
line(32,106,1066,106)
line(556,130,556,535)
label(34,150,'Existing observations',22,navy,700)
label(34,180,'Upper bound on the cool share at 2.12 μm',16,gray)
for t in (0,50,100):
    x=221+2.40*t
    line(x,228,x,474,orange if t==50 else '#c7d5dc',1.5,'4 4')
    label(x,217,str(t)+'%',15,orange if t==50 else gray,700,'middle')
for i,(case,tag) in enumerate([('primary','Baseline model'),('calibrators','Calibrator errors'),('night','Shared by night'),('null_only','Omit photometry'),('phot_only','Omit null'),('three_errors','Three errors')]):
    y=247+43*i
    val=limits[case]
    c=blue if val<50 else orange
    label(34,y+5,tag,16)
    line(221,y,221+2.40*val,y,c,13)
    label(533,y+5,f'{val:.1f}%',16,c,700,'end')
label(34,510,'A bar past 50% leaves the hypothesis open.',16,gray)
label(587,150,'Proposed simultaneous test',22,navy,700)
label(587,180,'Minimum 10.6 μm null if cool rings supply half',16,gray)
def xx(b):return 655+19*(b-4)
def yy(q):return 449-22*q
for y in (0,2,4,6,8,10):
    label(638,yy(y)+5,f'{y}%',15,gray,400,'end')
    line(654,yy(y),1042,yy(y))
for b in [4,16,18,20,22,24]:
    label(xx(b),474,str(b),15,navy,700 if b==20 else 400,'middle')
line(xx(20),224,xx(20),449,gray,1,'3 4')
for e,c,x,tag in [('calibrators',blue,593,'Calibrator errors'),('night',orange,829,'Shared by night')]:
    dot(x,210,c)
    label(x+14,215,tag,15,c,700)
    for r in records:
        if r['error']!=e:continue
        b=int(r['baseline_m'])
        y=100*float(r['null_floor'])
        dot(xx(b),yy(y),c)
        if b in (4,20):
            label(xx(b)+11 if b==4 else xx(b),yy(y)-(27 if e=="calibrators" else 6) if b==4 else yy(y)-(12 if e=="calibrators" else 18),f'{y:.2f}%',15,c,700,'start' if b==4 else 'middle')
label(842,510,'Projected baseline (metres)',16,gray,400,'middle')
line(32,544,1066,544)
label(34,573,'Left uses two error shifts unless marked. Right shows model bounds allowing each ring to shift in radius.',16)
label(34,598,'The proposed test assumes the same near-infrared deficit and does not use the 12 μm photometry.',16,gray)
s.append('</g></svg>')
Path('vega.svg').write_text('\n'.join(s)+'\n')
