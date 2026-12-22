"""An original graphic of the optimized fractions, independent of paper artwork."""
from pathlib import Path
from html import escape
import csv

def draw():
    with open('envelope.csv') as f:
        vals={(r['ringdown'],r['test'],r['objective']):100*float(r['feasible'])
              for r in csv.DictReader(f)}
    img=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 464" width="1000" height="464" role="img" aria-labelledby="title desc">',
         '<title id="title">How much spin energy could GW150914 have lost?</title>',
         '<desc id="desc">The late model admits 69.9 percent depletion and the peak model 88.2 percent. Only the expanded peak region crosses 90 percent.</desc>',
         '<rect width="1000" height="464" fill="#faf9f4"/>']
    ink='#152d41'
    grey='#43596a'
    red='#a43327'
    def label(x,y,t,size=17,color=ink,bold=False,align='start'):
        weight='700' if bold else '400'
        img.append(f'<text x="{x}" y="{y}" text-anchor="{align}" fill="{color}" font-family="DejaVu Sans, sans-serif" font-size="{size}" font-weight="{weight}">{escape(t)}</text>')
    def line(x,y,u,v,c,width=1,dash='none'):
        img.append(f'<path d="M{x:.3f},{y} L{u:.3f},{v}" stroke="{c}" stroke-width="{width}" stroke-dasharray="{dash}"/>')
    label(37,39,'GW150914   /   Two ways to measure the loss',27,ink,True)
    label(37,71,'Each point maximizes one fraction over the published mass and spin regions.',18,grey)
    for j,(mode,title,a,b,gate,ticks) in enumerate([
        ('depletion','Rotational reservoir depleted',50,100,90,[50,60,70,80,90,100]),
        ('export','Total mass-energy exported',3,5.5,5,[3,3.5,4,4.5,5,5.5])]):
        start=177+j*425
        def pos(val):
            return start+335*(val-a)/(b-a)
        label(start+167,127,title,18,ink,True,'middle')
        for tick in ticks:
            x=pos(tick)
            line(x,155,x,328,red if tick==gate else '#d6dbdc',1.5,'5 5' if tick==gate else 'none')
            label(round(x,2),352,f'{tick:g}%',15,red if tick==gate else grey,tick==gate,'middle')
        for i,(name,c,tag,sub) in enumerate([('late','#08685f','Late','+3 ms'),('peak','#4058a0','Peak','+ overtone')]):
            y=209+94*i
            if j==0:
                label(37,y-3,tag,21,c,True)
                label(37,y+19,sub,16,grey)
            l,m,r=[vals[name,test,mode] for test in ('shrink','nominal','expand')]
            line(pos(l),y,pos(r),y,c,4)
            for xx in [pos(l),pos(r)]:
                line(xx,y-7,xx,y+7,c,2)
            img.append(f'<circle cx="{pos(m):.3f}" cy="{y}" r="8" fill="{c}" stroke="#faf9f4" stroke-width="2"/>')
            img.append(f'<rect x="{pos(m)-36:.3f}" y="{y-35}" width="72" height="22" fill="#faf9f4"/>')
            label(round(pos(m),2),y-18,f'{m:.{1+j}f}%',18,c,True,'middle')
    line(37,375,956,375,'#c8d0d1')
    label(37,406,'Bars show the effect of shrinking or expanding both contours by 10%. They are sensitivity tests.',16,grey)
    label(37,435,'Dashed guides mark 90% depletion and 5% export. The two maxima can occur at different spins.',16,grey)
    Path('limits.svg').write_text('\n'.join(img+['</svg>','']),encoding='utf-8')
if __name__=='__main__':
    draw()
