"""Plot derived budgets only."""
import csv
from pathlib import Path


def rows(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


models=rows('models')
cuts=rows('shortfalls')[:12]
ink,muted,sea,rust,rule='#132d43','#435f70','#006d68','#a93b1a','#d7e2e6'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="675" viewBox="0 0 1120 675">',
     '<title>Constant loads and variable draws from Io’s southern Alfvén wing</title>',
     '<desc>The earlier model limits constant draw to 475 GW. Its weakest sampled margins are negative in three sectors. A proportional 70% draw fits in all twelve sectors.</desc>',
     '<rect width="1120" height="675" fill="#fafcfc"/>']


def text(x,y,word,size=17,color=ink,bold=False,anchor='start'):
    weight=700 if bold else 400
    out.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{word}</text>')


def line(x,y,a,b,color=rule,w=1):
    out.append(f'<path d="M{x} {y} L{a} {b}" stroke="{color}" stroke-width="{w}"/>')


text(35,47,'Could a collector at Io draw a steady 500 GW?',31,ink,True)
text(35,85,'Largest constant withdrawal consistent with all 1,050 southern spot estimates',20,muted)
for i,(row,label) in enumerate(zip(models,['2010 model','2013 VIP4 model','2013 shape at the 2010 mean'])):
    y=139+48*i
    val=float(row['fixed_cap_GW'])
    color=rust if val<500 else sea
    text(35,y+6,label,17)
    line(335,y,335+.74*val,y,color,17)
    text(max(719,348+.74*val),y+6,f'{val:.0f} GW',17,color,True)
line(705,117,705,257,ink,2)
text(705,278,'500 GW',16,ink,True,'middle')
line(35,298,1085,298)
text(35,335,'Smallest power margin in each 30° sector',22,ink,True)
text(35,366,'2010 model   /   After reserving energy for the southern main spot',17,muted)
for i,(name,color) in enumerate([('Fixed 500 GW',rust),('70% of supply',sea)]):
    line(707+190*i,358,728+190*i,358,color,10)
    text(738+190*i,364,name,16,color,True)
for tick in [-50,0,50,100,150,200,250]:
    y=562-tick*.65
    line(102,y,1080,y,ink if tick==0 else rule)
    text(90,y+5,str(tick),15,muted,False,'end')
text(18,406,'GW',15,muted,True)
for i,row in enumerate(cuts):
    x=143+81*i
    for field,offset,color in [('worst_fixed_margin_GW',-11,rust),('worst_fraction_margin_GW',11,sea)]:
        v=float(row[field])
        line(x+offset,562,x+offset,562-v*.65,color,17)
    text(x,624,row['sector_start_deg']+'°',16,ink,False,'middle')
text(590,655,'Io System III longitude at sector start   /   Negative values indicate a shortfall',17,muted,False,'middle')
Path('io.svg').write_text('\n'.join(out+['</svg>','']))
