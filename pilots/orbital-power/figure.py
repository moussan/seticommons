"""Render measured residual and scenario simulations without plotting dependencies."""
import csv
from pathlib import Path
import model as a

with open('trials.csv') as f:
    rates = {r['scenario']:float(r['flag_rate']) for r in csv.DictReader(f)}
ink,gray,green,orange,light = '#112d40','#445d6e','#006b65','#ab441d','#d8e2e9'
s = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 615" width="1100" height="615">',
     '<title>Orbital braking in the Double Pulsar</title>',
     '<desc>The measured excess is minus 37 ppm. An aligned brake predicts plus 162 ppm. Equal natural drag gives an identical flag rate.</desc>',
     '<rect width="1100" height="615" fill="#f8fafb"/>']


def label(x,y,msg,size=17,col=ink,bold=False,anchor='start'):
    weight = 700 if bold else 400
    s.append(f'<text x="{x}" y="{y}" fill="{col}" text-anchor="{anchor}" font-family="DejaVu Sans, sans-serif" font-weight="{weight}" font-size="{size}">{msg}</text>')


def line(x,y,j,k,c=light,w=1):
    s.append(f'<path d="M{x} {y} L{j} {k}" fill="none" stroke="{c}" stroke-width="{w}"/>')


def X(ppm):
    return 247+2.05*(ppm+160)


def dot(x,y,c):
    s.append(f'<circle cx="{x}" cy="{y}" r="7" fill="{c}"/>')


label(35,46,'Could a pulsar brake its own orbit?',32,ink,True)
label(35,82,'Excess orbital decay relative to general relativity, in parts per million',20,gray)
for t in [-150,-100,-50,0,50,100,150,200]:
    line(X(t),114,X(t),257,gray if t==0 else light)
    label(X(t),281,str(t),16,gray,False,'middle')
label(35,152,'Timing result',18,ink,True)
label(35,178,'Mean ± 1σ',16,gray)
mid = a.y*1e6
err = a.sigma*1e6
line(X(mid-err),151,X(mid+err),151,green,4)
for val in [mid-err,mid+err]:
    line(X(val),142,X(val),160,green,3)
dot(X(mid),151,green)
label(X(mid),131,f'{mid:.0f} ± {err:.0f}',17,green,True,'middle')
label(35,225,'0.5% beam',18,ink,True)
label(35,249,'Model predictions',16,gray)
for angle in [90,60,0]:
    val = 0 if angle==90 else a.target*1e6*(.5 if angle else 1)
    dot(X(val),224,orange)
    label(X(val),205,f'{angle}°   {val:+.0f}',17,orange,True,'middle')
line(35,306,1065,306)
label(35,348,'How often would the test flag extra decay?',23,ink,True)
for j,(key,name) in enumerate([('no_brake','No extra decay'),('rotated_60_0.005','Beam angled 60°'),('aligned_0.005','Aligned beam'),('natural_equal_work','Natural drag at equal power'),('no_brake_skip_external','No brake, corrections omitted')]):
    y=388+40*j
    val=rates[key]
    col = orange if j>2 else green
    label(35,y+6,name)
    line(344,y,974,y,light,16)
    line(344,y,344+630*val,y,col,16)
    label(1050,y+6,f'{100*val:.1f}%',17,col,True,'end')
label(35,597,'250,000 simulated measurements per case. The test can flag excess decay from either artificial or natural causes.',16,gray)
Path('recoil.svg').write_text('\n'.join(s+['</svg>','']))
