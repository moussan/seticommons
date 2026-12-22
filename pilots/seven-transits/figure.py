"""Plot the geometric and withheld-timing tests. Python standard library."""
import csv,math
from pathlib import Path
with open('observed.csv') as f:
    obs=list(csv.DictReader(f))
assert len(obs)==72
def xx(q):
    return round(86+876*math.log(q/.08)/math.log(12/.08),2)
def yy(v):
    return round(118+9.8*(10-v),2)
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1024 594" width="1024" height="594" role="img" aria-labelledby="t d">',
   '<title id="t">Kepler timing and geometry for 72 stars</title>',
   '<desc id="d">The one geometric match, KOI 144.01, worsened the prediction. The largest improvement was on KOI 128.01, which missed the density requirement.</desc>',
   '<rect width="1024" height="594" fill="#f8fafb"/>',
   '<g font-family="DejaVu Sans,Arial,sans-serif" fill="#182f45">']
def label(x,y,t,n=16,attr=''):
    s.append(f'<text x="{x}" y="{y}" {attr} font-size="{n}">{t}</text>')
def line(x,y,x1,y1,col='#d5dfe8',w=1):
    s.append(f'<path d="M{x},{y} L{x1},{y1}" stroke="{col}" stroke-width="{w}"/>')
label(40,46,'The timing and density tests picked different stars',29,'font-weight="bold"')
label(40,81,'A lead would need to fall inside the shaded band and above zero, then pass the controls.',18)
s.append(f'<rect x="{xx(7/1.5)}" y="118" width="{xx(10.5)-xx(7/1.5)}" height="{yy(-26)-118}" fill="#daeee9"/>')
for k in [-25,-20,-15,-10,-5,0,5,10]:
    line(86,yy(k),962,yy(k),'#627889' if k==0 else '#d5dfe8',2 if k==0 else 1)
    label(76,yy(k)+5,f'{k}',15,'text-anchor="end"')
for q in [.1,.2,.5,1,2,4,7,10]:
    line(xx(q),yy(-26),xx(q),yy(-26)+6,'#627889')
    label(xx(q),yy(-26)+25,q,16,'text-anchor="middle"')
label(26,294,'Validation improvement (Δχ²)',17,'text-anchor="middle" transform="rotate(-90 26 294)"')
label(522,534,'Stellar density / transit-fit density   ·   logarithmic scale',18,'text-anchor="middle"')
label(865,141,'Ring window',15,'text-anchor="middle" font-weight="bold" fill="#086c60"')
for r in obs:
    x,y=xx(float(r['density_ratio'])),yy(float(r['delta_chi2']))
    assert 86<=x<=962 and 118<=y<=yy(-26)
    if r['koi']=='144.01':
        s.append(f'<path d="M{x},{y-9} l9,9 -9,9 -9,-9 Z" fill="#047766"/>')
        line(x-6,y+7,x-27,y+36,'#047766',1.6)
        label(x-15,y+58,'KOI 144.01',16,'text-anchor="end" font-weight="bold" fill="#046757"')
        label(x-15,y+80,'−4.62',16,'text-anchor="end" fill="#046757"')
    elif r['koi']=='128.01':
        s.append(f'<circle cx="{x}" cy="{y}" r="7" fill="#AE4614"/>')
        label(x+12,y-5,'KOI 128.01   +6.36',16,'font-weight="bold" fill="#9d3c10"')
    else:
        s.append(f'<circle cx="{x}" cy="{y}" r="4.6" fill="#264D70" fill-opacity="0.75"/>')
label(40,572,'Each point is one host. Positive scores mean the fixed timing prediction improved the late fit.',16)
Path('timing.svg').write_text('\n'.join(s+['</g></svg>'])+'\n',encoding='utf-8')
