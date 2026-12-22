"""Original comparison of upper endpoints and fitted signal response."""
import csv
from pathlib import Path
from html import escape

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

def plot():
    rows=[r for r in read('fits') if r['scenario']=='baseline']
    targets=sorted([(max(float(a['fill_upper']),float(b['fill_upper'])),
                  a['planet'],float(a['fill_upper']),float(b['fill_upper']))
                  for a,b in zip(rows[::2],rows[1::2])])
    profile=[r for r in read('profiles') if float(r['offset'])==0
             and float(r['injected_peak_fraction'])==.75]
    img=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1110 640" width="1110" height="640" role="img" aria-labelledby="title desc">',
         '<title id="title">Selective sodium emission during transit</title>',
         '<desc id="desc">WASP-189b alone has both limits below 75%. A simulated narrow line at 75% of absorption depth can produce only a 15% change in a fitted line.</desc>',
         '<rect width="1110" height="640" fill="#f8f8f4"/>']
    ink='#172e41'
    grey='#425665'
    teal='#006864'
    copper='#a84513'
    def text(x,y,s,size=16,c=ink,bold=False,align='start'):
        w=700 if bold else 400
        img.append(f'<text x="{x:.2f}" y="{y}" text-anchor="{align}" font-family="DejaVu Sans, sans-serif" font-size="{size}" font-weight="{w}" fill="{c}">{escape(s)}</text>')
    def line(x,y,a,b,c,w=1,d='none'):
        img.append(f'<path d="M{x:.3f},{y} L{a:.3f},{b}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
    def mark(x,y,solid):
        if solid:
            img.append(f'<circle cx="{x:.3f}" cy="{y}" r="5.8" fill="{teal}"/>')
        else:
            img.append(f'<rect x="{x-5:.3f}" y="{y-5}" width="10" height="10" stroke="{copper}" stroke-width="2.3" fill="#f8f8f4"/>')
    text(33,45,'How much of the stronger sodium line could be filled?',29,ink,True)
    line(33,69,1077,69,'#c2cbca')
    text(33,109,'Upper limits from ten planets',21,ink,True)
    mark(42,145,True)
    text(57,150,'Weighted',16,teal)
    mark(170,145,False)
    text(186,150,'Unweighted',16,copper)
    text(571,150,'75% test',16,ink,True,'end')
    def xx(f):
        return 179+750*(f-.5)
    for v in [.5,.6,.7,.75,.8,.9,1.]:
        line(xx(v),177,xx(v),548,ink if v==.75 else '#d4dcde',
             1.5 if v==.75 else 1,'6 4' if v==.75 else 'none')
        if v!=.75:text(xx(v),574,f'{v:.0%}',15,grey,False,'middle')
    for i,(hi,name,a,b) in enumerate(targets):
        y=194+37*i
        text(33,y+6,name,16,ink,hi<.75)
        line(xx(a),y-4,xx(b),y+4,'#81939a',2)
        mark(xx(a),y-4,True)
        mark(xx(b),y+4,False)
    text(367,612,'Filled fraction of the original D2 depth',16,grey,False,'middle')
    line(601,98,601,610,'#c2cbca')
    text(633,109,'What if the emission is narrow?',21,ink,True)
    text(633,150,'Each synthetic peak fills 75% at line center.',16,grey)
    text(633,176,'The fitted depth can change much less.',16,grey)
    text(633,224,'Width ratio',15,grey,True)
    text(771,224,'Apparent filling after refitting',15,grey,True)
    for i,r in enumerate(profile):
        y=266+53*i
        value=float(r['fitted_fill'])
        text(633,y+6,f"{float(r['width_ratio']):.2f} ×",17,ink)
        line(763,y,763+295*value,y,teal,22)
        text(776+295*value,y+6,f'{value:.1%}',16,ink,True)
    text(633,544,'Width ratio compares the emission width',16,grey)
    text(633,568,'with the absorption width after instrumental',16,grey)
    text(633,592,'broadening. Both lines are centered.',16,grey)
    Path('comparison.svg').write_text('\n'.join(img+['</svg>','']),encoding='utf-8')
if __name__=='__main__':
    plot()
