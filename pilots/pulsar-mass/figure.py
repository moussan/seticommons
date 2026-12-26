"""Draw a stand-alone vector figure from the results. No libraries required."""
from analyze import evaluate, ROWS, cost, CAP
from pathlib import Path
import csv

here=Path(__file__).resolve().parent
v=evaluate(ROWS[1])
with (here/'conflict.csv').open() as f:
    qmin=float(next(r for r in csv.DictReader(f)
                    if r['star']=='Vela' and r['release']=='O4a')['mass_q_min'])
qmax=v['q_max']
teal, rust, ink, soft='#00716e','#a63d1e','#132f44','#476175'
lines=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 440" width="900" height="440">',
       '<title>Vela. A small mass needs at least 83.3% at twice the spin frequency, versus 5.8% allowed.</title>',
       '<rect width="900" height="440" fill="#fff"/>']
def text(x,y,t,size=16,colour=ink,align='start',weight=400):
    lines.append(f'<text x="{x}" y="{y}" fill="{colour}" text-anchor="{align}" font-family="DejaVu Sans, sans-serif" font-size="{size}" font-weight="{weight}">{t}</text>')
def line(x,y,u,w,colour,width=1,extra=''):
    lines.append(f'<path d="M{x:.2f} {y:.2f}L{u:.2f} {w:.2f}" stroke="{colour}" stroke-width="{width}" {extra}/>')
def X(q):
    return 84+770*q
def Y(m):
    return 364-740*m
text(30,34,'Vela  /  Where could 1% of spin-down power go?',24,ink,'start',700)
text(30,62,'Minimum added mass in Earth masses, within 335 km of the centre',17,soft)
text(84,104,f'Wave limit  ≤ {100*qmax:.1f}%',16,teal,'start',700)
text(854,104,f'Mass budget  ≥ {100*qmin:.1f}%',16,rust,'end',700)
for lo,hi,fc in [(0,qmax,'#d5f2eb'),(qmin,1,'#fce5d6')]:
    lines.append(f'<rect x="{X(lo):.2f}" y="119" width="{X(hi)-X(lo):.2f}" height="245" fill="{fc}"/>')
for j in range(4):
    m=j/10
    line(X(0),Y(m),X(1),Y(m),'#c6d2d9')
    text(70,Y(m)+5,f'{m:.1f}',15,soft,'end')
for j in range(6):
    text(X(j/5),390,str(j*20)+'%',15,soft,'middle')
for q,clr in [(qmax,teal),(qmin,rust)]:
    line(X(q),119,X(q),364,clr,1.5)
line(X(0),Y(CAP),X(1),Y(CAP),rust,2,'stroke-dasharray="7 6"')
text(158,Y(CAP)-10,'0.10 Earth masses',15,rust)
scale=v['unconstrained_min_earth_at_1pct']
path=' '.join(f'{X(j/500):.2f},{Y(scale*cost(j/500)):.2f}' for j in range(501))
lines.append(f'<polyline points="{path}" fill="none" stroke="{ink}" stroke-width="3.5"/>')
for q,clr in [(qmax,teal),(qmin,rust)]:
    lines.append(f'<circle cx="{X(q):.2f}" cy="{Y(scale*cost(q)):.2f}" r="6" fill="{clr}" stroke="white" stroke-width="2"/>')
text(172,212,'0.289 Earth masses',16,teal,'start',700)
line(X(qmax)+1,Y(scale*cost(qmax))+10,162,206,teal,1.5)
text(469,425,'Share of gravitational-wave power at twice the spin frequency',16,ink,'middle',700)
(here/'vela.svg').write_text('\n'.join(lines+['</svg>','']),encoding='utf-8')
