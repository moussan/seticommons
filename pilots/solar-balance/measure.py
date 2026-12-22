"""Re-extract the two public numerical data sets. Do not distribute the PDFs."""
import csv
import hashlib
from pathlib import Path
import re
import urllib.request
import numpy as np
import pymupdf as pdf

DIGEST = {
    '1907.13143v1': 'c55bd0cf8060af6708b4ac63f33ef9e0563b9aa6552c61de19d92947787bbeeb',
    '2311.16226v2': 'ba8b44a03c48308a8f00b5ad5d6c698225de9d4f7f2c6534e8923b625139a2c9',
}
YEAR = 31557600
MASS_G = 1.99e33  # Finley et al., p. 3
CONVERT = 1e12 * YEAR / MASS_G * 1e14
PHOTON = 8.4984e11  # MeV per cm^2 per second, Gonzalez-Garcia et al. p. 6
Q = 26.73097  # MeV, Vescovi et al. Eq. 3


def source(key):
    path = Path(key + '.pdf')
    if path.exists():
        raw = path.read_bytes()
    else:
        with urllib.request.urlopen('https://arxiv.org/pdf/' + key, timeout=45) as r:
            raw = r.read(4000000)
    if hashlib.sha256(raw).hexdigest() != DIGEST[key]:
        raise ValueError('Check version and provenance for ' + key)
    if not path.exists():
        path.write_bytes(raw)
    return pdf.open(stream=raw, filetype='pdf')


def save(name, headings, rows):
    with open(name+'.csv','w',newline='') as file:
        w = csv.writer(file,lineterminator='\n')
        w.writerow(headings.split())
        for row in rows:
            w.writerow([format(x,'.10g') if isinstance(x,(np.floating,float)) else x for x in row])


def flux():
    with source('2311.16226v2') as d:
        lines = d[5].get_text().split('Table 1.')[0].splitlines()
        eq = d[11].get_text()
    names = ['pp','7Be','pep','13N','15O','17F','8B','hep']
    energy, absolute, reduced = [],[],[]
    for name in names:
        i = lines.index(name)
        ref, alpha = lines[i+1:i+3]
        value, power = ref.split(' × 10')
        energy.append(float(alpha))
        block = eq.split('Φ'+name+' = ')[1].split(' cm')[0]
        absolute.append(float(block.split('+')[0])*10**int(block.split('× 10')[1]))
        factor = float(eq.split('f'+name+' = ')[1].split('+')[0])
        reduced.append(factor*float(value)*10**int(power))
    assert '1.038+0.069\n−0.060 [+0.17\n−0.15]' in eq
    results = []
    for method,arr in [('absolute',absolute),('normalized',reduced)]:
        heat = np.dot(energy,arr)/PHOTON
        escaping = np.dot(Q/2-np.array(energy),arr)/PHOTON
        total = sum(arr)*Q/2/PHOTON
        assert abs(heat+escaping-total)<1e-12 and abs(heat-1.038)<.002
        results.append([method,heat,escaping,total,heat-1.038,escaping/heat])
    save('fusion','input heat_over_light neutrino_over_light total_over_light '
         'heat_minus_published neutrino_per_heat',results)
    return results[0][-1]


def markers(page,which):
    # Linear time series, then log scatter plot. The latter has five legend dots.
    points = []
    for obj in page.get_drawings():
        r = obj['rect']
        if obj['type']!='fs' or len(obj['items'])!=8:
            continue
        x,y = (r.x0+r.x1)/2,(r.y0+r.y1)/2
        if which==1 and 2.7<r.width<2.9 and 202.43<y<323.03:
            t = 1960+60*(x-346.537598)/(554.769348-346.537598)
            val = 3.5*(323.021240-y)/(323.021240-202.435181)
        elif which==2 and 4.3<r.width<4.5 and 69.91<y<272.26:
            if abs(x-504.39)<.01 and 210<y<253:
                continue
            t = 0.
            val = 2**((200.1060-y)/(200.1060-124.3212))
        else:
            continue
        a,b,c = obj['fill']
        cycle = 20 if max(a,b,c)-min(a,b,c)<.01 else 24 if c>.9 else 23 if a<.1 else 22 if b>.5 else 21
        points.append((t,val,cycle))
    return np.array(points).T


def wind():
    with source('1907.13143v1') as doc:
        t,v,c = markers(doc[2],1)
        _,cross,cc = markers(doc[4],2)
        avg, = [o['rect'].y0 for o in doc[2].get_drawings() if o['type']=='s'
                and o['rect'].width>200 and o['rect'].height==0 and 270<o['rect'].y0<276]
    line = 3.5*(323.021240-avg)/(323.021240-202.435181)
    assert len(t)==len(cross)==688 and abs(line-v.mean())<1e-5
    checks,rows = [],[]
    for group in [20,21,22,23,24,0]:
        mask = c==group if group else t>0
        a = np.sort(v[mask])
        b = np.sort(cross[cc==group]) if group else np.sort(cross)
        assert len(a)==len(b)
        err = np.max(abs(a-b))
        checks.append([group or 'all',len(a),a.mean(),b.mean(),err])
        assert err<.0001
        rows.append([group or 'all',len(a),a.mean(),np.std(a),a.mean()*CONVERT])
    # The time coordinate is estimated from the plot. Use explicit windows.
    for start,stop in [(1990,2009)]+[(j,j+11.2) for j in range(1990,1998)]:
        a = v[(t>=start)&(t<stop)]
        rows.append([f'{start}-{stop:g}',len(a),a.mean(),a.std(),a.mean()*CONVERT])
    save('wind','group n mean_Tg_s sd_Tg_s loss_1e14_per_year',rows)
    save('crosscheck','cycle n linear_mean_Tg_s log_mean_Tg_s max_sorted_gap_Tg_s',checks)
    print('Mean-line comparison',v.mean(),line)
    return v.mean()*CONVERT


if __name__=='__main__':
    print(flux(),wind())
