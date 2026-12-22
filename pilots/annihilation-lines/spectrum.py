"""Read only the bulge crosses on page 6 of the version-pinned paper."""
from pathlib import Path
import hashlib
from urllib.request import urlopen
import pymupdf
import numpy as np

URL='https://arxiv.org/pdf/1512.00325v1'
HASH='17e22bca0f1e3f62e10086705536bf7822adcfc48ec3f6a40717ceda507b6731'

def get():
    path=Path('spi.pdf')
    if not path.exists():
        with urlopen(URL,timeout=35) as fp:
            pdf=fp.read(4800000)
        if hashlib.sha256(pdf).hexdigest()!=HASH:
            raise ValueError('Verify document version')
        with path.open('xb') as file:
            file.write(pdf)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASH
    with pymupdf.open(path) as doc:
        page=doc[5]
        assert 'Total Bulge spectrum' in page.get_text(clip=pymupdf.Rect(0,0,304,255))
        items=[q for q in page.get_drawings() if q['color']==(0.,0.,0.)
               and q['rect'].x1<310 and len(q['items'])==1 and q['width']]
    def strokes(width):
        return [q['rect'] for q in items if round(q['width'],3)==width]
    axes=strokes(.280)
    ticks=sorted({a.y0 for a in axes if 3.7<a.width<3.8 and a.x0<85},reverse=True)
    bounds=[a for a in axes if a.width>180][0]
    assert len(ticks)==5
    yscale=(ticks[0]-ticks[4])/.4
    assert np.max(abs((ticks[0]-np.array(ticks))/yscale-.1*np.arange(5)))<.00005
    crosses=strokes(.373)
    hor=sorted([a for a in crosses if 2.3<a.width<2.4 and a.height==0],key=lambda a:a.x0)
    ver=sorted([a for a in crosses if a.height>5 and a.width==0],key=lambda a:a.x0)
    points=strokes(.187)
    assert len(hor)==len(ver)==80 and len(points)==160
    y,err=[],[]
    for i,(h,v) in enumerate(zip(hor,ver)):
        expected=bounds.x0+(i+.5)*bounds.width/80
        assert abs(v.x0-expected)<.012 and abs(v.x0-(h.x0+h.x1)/2)<.012
        assert abs((v.y0+v.y1)/2-h.y0)<.012
        assert all(abs(pt.x0-v.x0)<.012 and abs(pt.y0-h.y0)<.012
                   for pt in (points[i],points[80+i]))
        y.append((ticks[0]-h.y0)/yscale)
        err.append(v.height/2/yscale)
    return 490.25+.5*np.arange(80),np.array(y),np.array(err)
