"""Build a standalone chart using derived limits only."""
import csv
from pathlib import Path


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


limits = {r['case']:float(r['mixture_upper']) for r in read('limits')}
tilts = read('orientation')
ink, muted, green, red, grid = '#12283c','#48627a','#00746c','#ae3d1b','#d9e3e7'
s = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 560" width="1160" height="560">',
     '<title>Limits for a uniform belt of flat panels in the F ring</title>',
     '<desc>Mixed tilts allow an area ratio up to 0.277. Higher error or light dilution lets 0.30 survive.</desc>',
     '<rect width="1160" height="560" fill="#fafcfd"/>']


def label(x,y,msg,size=17,color=ink,anchor='start',bold=False):
    weight = 700 if bold else 400
    s.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" '
             f'font-family="DejaVu Sans, sans-serif" text-anchor="{anchor}">{msg}</text>')


def line(x,y,j,k,col=grid,w=1,style=''):
    s.append(f'<path d="M{x} {y} L{j} {k}" stroke="{col}" stroke-width="{w}" {style}/>')


def dot(x,y,r,col):
    s.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{col}"/>')


def X(x):
    return 86+4.75*x


def Y(y):
    return 439-826*y


def Z(x):
    return 840+(x-.24)*1800


label(36,46,'How much panel area could fit in Saturn’s F ring?',30,bold=True)
label(36,80,'36 Cassini stellar crossings   /   Upper limits in square metres of panel per square metre of ring plane',18,muted)
line(36,102,1124,102)
label(36,140,'One tilt or a mixture',21,bold=True)
label(596,140,'Which assumptions matter?',21,bold=True)
line(558,128,558,492)
dash = 'stroke-dasharray="6 5"'
for tick in [0,.1,.2,.3]:
    line(X(0),Y(tick),X(90),Y(tick))
    label(73,Y(tick)+6,f'{tick:.1f}',16,muted,'end')
for tick in range(0,91,15):
    label(X(tick),462,f'{tick}°',16,muted,'middle')
label(302,492,'Panel tilt from the ring plane',16,muted,'middle')
line(X(0),Y(.30),X(90),Y(.30),red,2,dash)
label(510,Y(.3)-10,'Tested area 0.30',16,red,'end',True)
line(X(0),Y(limits['primary']),X(90),Y(limits['primary']),green,2)
label(510,230,'Mixed tilts 0.277',16,green,'end',True)
points = ' '.join(f"{X(float(r['tilt_deg'])):.2f},{Y(float(r['single_tilt_area_cap'])):.2f}" for r in tilts)
s.append(f'<polyline points="{points}" fill="none" stroke="{ink}" stroke-width="4" stroke-linejoin="round"/>')
dot(X(17.16),Y(.240101),6,ink)
label(280,306,'Single tilt',16,ink,'start',True)
label(280,328,'Best near 17°',16)
for t in [.24,.30,.36]:
    line(Z(t),192,Z(t),439,red if t==.30 else grid,1.5,dash if t==.30 else '')
    label(Z(t),462,f'{t:.2f}',16,red if t==.30 else muted,'middle')
label(Z(.3),178,'0.30',16,red,'middle',True)
for n,(description,key) in enumerate([('Rounding only','error_0.00'),('2 pt error allowance','primary'),
                                     ('4 pt error allowance','error_0.04'),('90% resolved','resolved_0.90'),
                                     ('Omit δ Virginis','omit_δVir'),('Omit α Trianguli Australis','omit_αTrA')]):
    y=210+43*n
    val=limits[key]
    c=green if val<.30 else ink
    label(596,y+5,description,16,ink,'start',n==1)
    line(Z(.24),y,Z(val),y,c,3)
    dot(Z(val),y,6,c)
    label(Z(val)-36 if n==1 else Z(val)+12,y-10 if n==1 else y+5,f'{val:.3f}',16,c,'start',True)
label(950,492,'Mixed-tilt limit',16,muted,'middle')
line(36,509,1124,509)
label(36,538,'Each scenario changes one assumption. Baseline allows two percentage points of transmission error plus rounding.',16,muted)
Path('tilt.svg').write_text('\n'.join(s+['</svg>','']))
