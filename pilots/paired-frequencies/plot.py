"""Compare the null-reference percentiles and retention sensitivity."""
import csv
from pathlib import Path
def read(name):
    with open(name) as f:return list(csv.DictReader(f))
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="548" viewBox="0 0 1000 548" role="img" aria-labelledby="title desc">',
'<title id="title">The frequency-pair result depends on which detections are retained</title>',
'<desc id="desc">The primary score is at the ninth percentile of the shuffle distribution. Excluding three flagged bursts moves it to the ninety-first percentile. Simulations show that even an ideal signal degrades rapidly as detections are lost.</desc>',
'<rect width="1000" height="548" fill="#f8fafb"/>',
'<g font-family="DejaVu Sans,Arial,sans-serif" fill="#182F45">']
def label(x,y,t,size=16,a=''):
    s.append(f'<text x="{x}" y="{y}" font-size="{size}" {a}>{t}</text>')
def line(x1,y1,x2,y2,c,w=1):
    s.append(f'<path d="M{x1},{y1} L{x2},{y2}" stroke="{c}" stroke-width="{w}"/>')
def dot(x,y,c):
    s.append(f'<circle cx="{x}" cy="{y}" r="6.5" fill="{c}"/>')
bold='font-weight="bold"'
mid='text-anchor="middle"'
label(36,45,'Which bursts make a pair?',30,bold)
label(36,77,'Two CHIME repeaters provided enough detections for the test. Selection changed the result.',18)
line(36,98,962,98,'#bacbd3')
label(36,136,'Where the observed score falls',20,bold)
label(36,162,'Percentile among shuffled orders',16)
label(635,136,'Losing pulses breaks pairs',20,bold)
label(635,162,'Simulated signals below a fixed cutoff',16)
names=['Primary','405–795 MHz','Single component','Omit 20180916B','Linear frequency','Unflagged only','Include 800.2 MHz']
def x(p):return 231+307*p
for p in (0,.5,1):
    line(x(p),189,x(p),445,'#cddde3')
    label(x(p),465,str(int(100*p))+'%',14,mid)
for i,r in enumerate(read('results.csv')):
    y=202+38*i
    p=float(r['lower_tail'])
    c='#0A7064' if i==0 else '#AF491A' if i==5 else '#355974'
    label(36,y+5,names[i],16,bold if i in (0,5) else '')
    line(x(0),y,x(1),y,'#d8e2e8')
    dot(x(p),y,c)
    label(x(p)+12,y+5,f'{p*100:.1f}%',14,f'fill="{c}"')
line(602,119,602,474,'#bacbd3')
for i,r in enumerate(read('missing.csv')[1:]):
    y=204+68*i
    f=float(r['share'])
    label(635,y+1,f"{float(r['retention']):.0%} retained",15)
    label(961,y+1,f'{f:.1%}',16,'text-anchor="end" font-weight="bold"')
    line(635,y+20,961,y+20,'#d8e2e8',12)
    line(635,y+20,635+326*f,y+20,'#0a7064',12)
label(36,505,'Lower percentiles favor pairing. The primary test needed 1% or less to trigger follow-up.',16)
label(36,529,'The simulation uses an idealized model and a separate benchmark calibrated on independent draws.',15)
Path('pairing.svg').write_text('\n'.join(s+['</g></svg>'])+'\n',encoding='utf-8')
