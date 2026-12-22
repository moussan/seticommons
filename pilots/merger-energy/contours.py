"""Read Figure 4 contours only. The source paper stays outside the repository."""
from pathlib import Path
import hashlib
from urllib.request import urlopen
import pymupdf
import numpy as np

URL="https://arxiv.org/pdf/2012.04486v2"
SHA="291d187b937e3495d13932ccf9ba8ff23b1d1fb370c383bfadbe0fa64aa85951"
CENTERS={"prediction":(69.58,.68),"late":(71.64,.74),"peak":(67.64,.63)}

def pdf():
    f=Path("isi.pdf")
    if not f.exists():
        with urlopen(URL,timeout=45) as src:
            data=src.read(3500000)
        if hashlib.sha256(data).hexdigest()!=SHA:
            raise ValueError("Check article version")
        with f.open("xb") as target:
            target.write(data)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=SHA:
        raise ValueError("Unexpected article")
    return f

def load():
    with pymupdf.open(pdf()) as paper:
        p=paper[2]
        text=p.get_text()
        assert "FIG. 4." in text and "Contours enclose 90%" in text
        assert all(str(m) in text for m,s in CENTERS.values())
        paths=p.get_drawings()
    box=paths[1]['rect']
    xs=[q['rect'].x0 for q in paths[2:8]]
    ys=[q['rect'].y0 for q in paths[8:14]]
    assert np.max(abs(np.linspace(box.x0,box.x1,6)-xs))<.0001
    assert np.max(abs(np.linspace(box.y1,box.y0,6)-ys))<.0001
    shapes={}
    for idx,name,n,color in [(14,'prediction',83,'377eb8'),(15,'peak',98,'66c2a5'),
                             (16,'late',117,'fc8d62')]:
        path=paths[idx]
        assert bytes(round(255*q) for q in path['color']).hex()==color
        edges=path['items']
        assert len(edges)==n and all(r[0]=='l' for r in edges)
        assert all(a[2]==b[1] for a,b in zip(edges,edges[1:]+edges[:1]))
        points=np.array([[50+50*(v.x-box.x0)/box.width,(box.y1-v.y)/box.height]
                         for _,v,_ in edges])
        assert np.all((points[:,1]>0)&(points[:,1]<1))
        shapes[name]=points
    return shapes

if __name__=='__main__':
    for name,p in load().items():
        print(name,len(p),p.min(axis=0),p.max(axis=0))
