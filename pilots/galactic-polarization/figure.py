"""Plot the flux bound and the limiting window's vector cancellation."""
from pathlib import Path
from html import escape
import csv

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

critical = read('losses')
window = read('decomposition')[4]
net = float(window['net_linear_mJy'])
carrier = float(window['beacon_I'])
obs = read('measurements')[4]
assert obs['GHz']=='215.1' and obs['date']=='2017-04-07'
s = ['<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="t d" width="1060" height="610" viewBox="0 0 1060 610">',
     '<title id="t">How much polarized emission can hide against Sagittarius A*?</title>',
     '<desc id="d">At full linear polarization the central ceiling is 1.287 Jy and the stressed ceiling 1.458 Jy. At the limiting frequency a 500 mJy beacon and an opposing 331 mJy background produce just 169 mJy net linear polarization.</desc>',
     '<rect width="1060" height="610" fill="#fbfaf6"/>',
     '<g font-family="DejaVu Sans,sans-serif">']
ink,muted,blue,red,teal = '#172f42','#425a6a','#225785','#ae422c','#007463'
def text(x,y,string,size=16,color=ink,bold=400,align='start'):
    s.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{bold}" text-anchor="{align}" fill="{color}">{escape(string)}</text>')
def line(x1,y1,x2,y2,c,w=1,dash='none'):
    s.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def dot(x,y,c):
    s.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{c}" stroke="white" stroke-width="1.6"/>')
text(38,46,'A bright carrier can leave a small polarization signal',30,ink,700)
text(39,80,'Sagittarius A*   /   ALMA Band 6   /   6–7 April 2017',18,muted)
line(38,103,1022,103,'#c7cfcf')
text(38,145,'When does 1.50 Jy become impossible?',21,ink,700)
text(39,177,'Upper bound from 215.1 GHz on 7 April, in Jy',16,muted)
def x(p):return round(92+395*(p-.5)/.5,2)
def y(b):return round(460-290*(b-1.2),2)
for b in [1.2,1.5,1.8,2.1]:
    line(x(.5),y(b),x(1),y(b),red if b==1.5 else '#d3dada',1.5,'5 4' if b==1.5 else 'none')
    text(78,y(b)+6,f'{b:.1f}',16,red if b==1.5 else ink,400,'end')
for n in range(5,11):
    text(x(n/10),487,f'{n*10}%',15,muted,400,'middle')
for row,col in zip(critical,[blue,teal]):
    p0 = float(row['critical_linear_fraction'])
    pts = ' '.join(f'{x(i/500)},{y(1.5*(1+p0)/(1+i/500))}' for i in range(250,501))
    s.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="4"/>')
    dot(x(p0),y(1.5),col)
    text(x(p0)-7,y(1.5)+24,f'{100*p0:.1f}%',15,col,700,'end')
text(286,522,'Received linear polarization of carrier',16,ink,400,'middle')
for a,c,label in [(98,blue,'Central'),(267,teal,'Stress test')]:
    line(a,555,a+33,555,c,4)
    text(a+42,561,label,16,c,700)
line(530,128,530,570,'#c7cfcf')
text(558,145,'How could 0.50 Jy stay hidden?',21,ink,700)
text(559,177,'Polarized flux along the measured direction, in mJy',16,muted)
def axis(b):return round(575+406*b/500,2)
for b in [0,net,carrier]:
    line(axis(b),213,axis(b),455,'#d3dada',1.3,'4 5')
    text(axis(b),480,f'{b:.0f}',15,muted,400,'middle')
for a,b,h,c,label in [(0,carrier,259,blue,'Hypothetical carrier   +500'),
                        (carrier,net,344,red,f'Background   −{carrier-net:.0f}'),
                        (0,net,429,teal,f'Measured net   +{net:.0f}')]:
    sign = 1 if b>a else -1
    end = axis(b)-sign*16
    text(axis(min(a,b)),h-22,label,17,c,700)
    line(axis(a),h,end,h,c,8)
    s.append(f'<polygon points="{axis(b)},{h} {end},{h-10} {end},{h+10}" fill="{c}"/>')
text(558,524,'Opposite directions in Q and U correspond to',16,muted)
text(558,548,'electric fields polarized at right angles.',16,muted)
s.append('</g></svg>')
Path('polarization.svg').write_text('\n'.join(s)+'\n')
