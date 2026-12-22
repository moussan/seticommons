"""Original SVG of band limits and power under two correlation assumptions."""
import csv
from pathlib import Path

def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

ink='#162f48'
muted='#485f74'
red='#b7411a'
sea='#00736b'
grid='#d7e2e8'
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="545" viewBox="0 0 1080 545" role="img">',
   '<title>Rotation changes the upper limit on thermal output during a shadow</title>',
   '<rect width="1080" height="545" fill="white"/>','<g font-family="DejaVu Sans, sans-serif">']
def lab(x,y,v,n=15,c=ink,b=0,a='start'):
    s.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{n}" fill="{c}" font-weight="{700 if b else 400}" text-anchor="{a}">{v}</text>')
def line(x,y,u,v,c=grid,w=1,d='none'):
    s.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
def dot(x,y,r,c):
    s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}"/>')

lab(29,39,'How much heat could the asteroid pair have kept radiating?',26,ink,1)
lab(29,70,'Patroclus and Menoetius   /   Spitzer IRS   /   24 June 2006   /   First eclipse',17,muted)
line(29,88,1051,88)
lab(29,126,'A   Fraction of pre-eclipse brightness',19,ink,1)
lab(29,152,'One-sided limits with shared errors within each band',15,muted)
lab(594,126,'B   Chance of rejecting the 98% model',19,ink,1)
lab(594,152,'200,000 simulations per case with a rotation allowance',15,muted)
line(564,106,564,478)
X=lambda z:145+(z-.85)*1850
for k in [85,90,95,100,105]:
    x=X(k/100)
    line(x,209,x,419)
    lab(x,443,str(k)+'%',14,muted,0,'middle')
for y in (246,318,390):line(X(.98),y-34,X(.98),y+10,red,2,'5 4')
lab(X(.98),194,'98% target',15,red,1,'middle')
data=[r for r in rows('bands') if r['visit']=='1.2' and r['model']=='coherent']
for j,row in enumerate(data):
    y=246+72*j
    lab(29,y+6,row['low_um']+'–'+row['high_um']+' µm',16,ink,1)
    a,b,c=[X(float(row[t])) for t in ['mean','upper','upper_rotation']]
    line(a,y,b,y,sea,3)
    line(b,y,c,y,red,3)
    line(b,y-9,b,y+9,sea,3)
    line(c,y-9,c,y+9,red,3)
    dot(a,y,6,ink)
    lab(a,y-13,f"{float(row['mean']):.1%}",15,ink,1,'middle')
    lab(b-9,y+24,f"{float(row['upper']):.2%}",14,sea,1,'end')
    lab(c+6,y+24,f"{float(row['upper_rotation']):.2%}",14,red,1)
lab(29,476,'●  Mean',15,ink,1)
lab(144,476,'┃ Fixed baseline',15,sea,1)
lab(341,476,'┃ Allow rotation',15,red,1)
Y=lambda z:410-200*z
for k in [0,25,50,75,100]:
    y=Y(k/100)
    lab(636,y+5,str(k)+'%',14,muted,0,'end')
    line(645,y,1048,y)
for j,(mode,color,label) in enumerate([('coherent_by_band',sea,'Independent bands'),('coherent_all',ink,'Shared across bands')]):
    lab(606+j*215,190,'■ '+label,15,color,1)
    data=[r for r in rows('trials') if r['noise']==mode and r['rule']=='coherent_rotation' and float(r['log_fade'])==0]
    for i,row in enumerate(data):
        x=687+i*80
        y=Y(float(row['rate']))
        line(x-13+26*j,410,x-13+26*j,y,color,21)
        if j==0:lab(x,435,f"{1-float(row['intrinsic_ratio']):.0%}",15,muted,0,'middle')
lab(844,475,'True dimming in all three bands',15,ink,1,'middle')
line(29,494,1051,494)
lab(29,525,'The shortest band’s upper limit crosses 98% when rotation is allowed. Simulations in B assume zero actual drift.',15,muted)
Path('limits.svg').write_text('\n'.join(s+['</g></svg>','']))
