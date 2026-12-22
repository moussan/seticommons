"""Read only the selected published figure panels. No input figures are exported."""
import hashlib
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pymupdf
from PIL import Image

SOURCES = {
    'b.pdf': ('147405/1/Bonfond_2013-IFP_brightness.pdf',
              'ac726d7d7814f51817295fdd746f2267a5d6fe094d107ea43e81e70d62a4c299'),
    'h.pdf': ('71418/1/Hess_2010.pdf',
              '71f293dc396d789c24848b29b2a2292778f7eef81e46210b89ddd14e86a06dc6')}


def source(name):
    path = Path(name)
    tail, sha = SOURCES[name]
    if not path.exists():
        with urlopen('https://orbi.uliege.be/bitstream/2268/'+tail, timeout=35) as f:
            b = f.read(4_000_000)
        assert hashlib.sha256(b).hexdigest() == sha
        path.write_bytes(b)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    return pymupdf.open(name)


def spots():
    with source('b.pdf') as doc:
        paths = [s for s in doc[6].get_drawings() if s['rect'].y0>510 and s['rect'].x0>320]
    black = [s['items'] for s in paths if s['color']==(0,0,0) and len(s['items'])==10500]
    assert len(black)==2 and black[0]==black[1]
    # The first line of each 10-segment star is horizontal through its center.
    xy = np.array([[(a.x+b.x)/2,a.y] for _,a,b in black[0][::10]])
    # Extract gray error bars independently of the black symbols.
    bars = np.array([[(r.x0+r.x1)/2,(r.y0+r.y1)/2,r.height/2]
                     for s in paths if len(s['items'])==5 and s['color'] and
                     .42<s['color'][0]<.43 for r in [s['rect']]])
    assert len(xy)==len(bars)==1050 and np.max(abs(xy-bars[:,:2]))<.08
    print('bars',bars.shape,'markers',xy.shape)
    x,y = xy.T
    lon = (x-328.416)*400/(545.685-328.416)
    uv = (675.884-y)*50/(675.884-515.553)
    print('range',lon.min(),lon.max(),uv.min(),uv.max())
    assert np.all((lon>=0)&(lon<360)&(uv>0)&(uv<50))
    assert len(np.unique(xy,axis=0))==len(xy)
    return lon,uv,bars[:,2]*50/(675.884-515.553)


def power(threshold=70):
    with source('h.pdf') as doc:
        ref, = doc[5].get_images()
        img = np.array(Image.open(BytesIO(doc.extract_image(ref[0])['image'])))
    assert img.shape==(385,501)
    # Restrict to panel c. Avoid the label and the two horizontal axis rules.
    x = np.arange(69,479)
    y = np.arange(236,341)
    darkness = 255-img[y[:,None],x]
    sel = ((x>70) | (y[:,None]>285)) & ((x>85) | (y[:,None]>263))
    ink = np.where(sel & (darkness>threshold),darkness,0.)
    valid = ink.sum(0)>0
    ys = (y@ink[:,valid])/ink[:,valid].sum(0)
    lon = (x[valid]-59.5)*360/(487-59.5)
    watts = 500+500*(344-ys)/(344-232.5)
    assert np.max(abs(np.diff(watts))) < 16 and len(lon)>395
    print('supply',len(lon),lon.min(),lon.max(),watts.min(),watts.max(),np.diff(lon).max())
    return lon,watts


SOURCES['h2.pdf'] = ('154993/1/Hess_2013-IFP_brightness.pdf',
                     '6c3c30ed20fab4a883972fca50e59650af4c2ac9d39f2f583d3c57cabadfe3a8')


def updated():
    # Post-plan comparison. Only the solid VIP4 line in Hess et al. 2013 Fig 3c.
    with source('h2.pdf') as doc:
        ref, = doc[3].get_images()
        img = np.array(Image.open(BytesIO(doc.extract_image(ref[0])['image'])))
    assert img.shape==(1307,1769)
    x = np.arange(193,1730)
    lon = (x-157.5)*360/(1765-157.5)
    y = np.arange(930,1190)
    # Keep the upper continuous curve, masking the title and key.
    mask = ((lon>100) | (y[:,None]>955)) & ((lon<268) | (y[:,None]>1010))
    ink = (img[y[:,None],x]<120)&mask
    assert ink.any(0).all()
    top = ink.argmax(0)
    line = ink & (np.arange(len(y))[:,None]<=top+4)
    center = (y@line)/line.sum(0)
    gw = 800+600*(1220.5-center)/(1220.5-908.5)
    assert np.max(abs(np.diff(gw)))<9
    print('alternate VIP4 range',gw.min(),gw.max())
    return lon,gw
