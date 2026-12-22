"""Draw the published fresh-mixture limits from the 37 selected rows."""
from pathlib import Path
import csv

with open('bounds.csv',encoding='utf-8',newline='') as f:
    rows = sorted(csv.DictReader(f), key=lambda r: (float(r['u2']),float(r['u0'])))
assert len(rows)==37
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="550" viewBox="0 0 1040 550" role="img" aria-labelledby="title desc">',
       '<title id="title">How much of the measured iron could come from the model alloy?</title>',
       '<desc id="desc">Conditional upper bounds for 37 white dwarfs. The nominal, expanded and doubled-ratio bounds fall below 50 percent for 33, 25 and 13 objects, respectively.</desc>',
       '<rect width="1040" height="550" fill="#f8fafb"/>',
       '<g font-family="DejaVu Sans,Arial,sans-serif" fill="#142D42">']
def text(x,y,s,size=16,extra=''):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" {extra}>{s}</text>')
def line(x1,y1,x2,y2,col,w=1,extra=''):
    svg.append(f'<path d="M{x1},{y1} L{x2},{y2}" stroke="{col}" stroke-width="{w}" {extra}/>')
def marker(x,y,mode):
    if mode=='u0':
        svg.append(f'<circle cx="{x}" cy="{y}" r="4.8" fill="#164363"/>')
    if mode=='u2':
        svg.append(f'<rect x="{x-5}" y="{y-5}" width="10" height="10" fill="#008472"/>')
    if mode=='u_stress':
        svg.append(f'<path d="M{x-8},{y} L{x},{y-8} L{x+8},{y} L{x},{y+8} Z" fill="none" stroke="#A64B18" stroke-width="2"/>')
def top(v): return round(430-290*v,2)
text(42,46,"Could an alloy supply half the observed iron?",29,'font-weight="bold"')
text(42,78,"Upper bounds on the share of iron from a freshly mixed 74% Fe, 18% Cr, 8% Ni component",18)
for k,x,label in [('u0',54,'Nominal'),('u2',255,'Expanded errors'),('u_stress',534,'Expanded ratios doubled')]:
    marker(x,109,k)
    text(x+17,115,label,17)
for n in (0,25,50,75,100):
    y=top(n/100)
    line(92,y,984,y,'#718693' if n==50 else '#D8E2E8',2 if n==50 else 1,'stroke-dasharray="7 4"' if n==50 else '')
    text(78,y+6,f'{n}% ',16,'text-anchor="end"')
for i,r in enumerate(rows):
    x=105+24*i
    a,b,c=(top(float(r[key])) for key in ('u0','u2','u_stress'))
    line(x,a,x,c,'#B4C7D2',2)
    marker(x,c,'u_stress')
    marker(x,b,'u2')
    if a!=b: marker(x,a,'u0')
    else: svg.append(f'<circle cx="{x}" cy="{a}" r="3" fill="#132739"/>')
    if i==0 or i==36 or (i+1)%5==0: text(x,457,i+1,15,'text-anchor="middle"')
text(535,487,"White dwarfs ranked by the expanded bound",17,'text-anchor="middle"')
text(43,526,"Below the dashed line, the model cannot supply half the iron. A high bound alone gives no evidence of an alloy.",16)
svg.append('</g></svg>')
Path('iron-bounds.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
