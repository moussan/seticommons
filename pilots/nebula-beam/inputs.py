"""Retrieve public data only. Parse one paper and four atomic data tables."""
from functools import lru_cache
from pathlib import Path
from urllib.request import urlopen
import hashlib,csv
import numpy as np
from astropy.io import fits
import pymupdf

BASE='https://raw.githubusercontent.com/Morisset/PyNeb_devel/7aab5be7cf460e5e063a005253b1d60cffb63ecb/pyneb/'
FILES={
'hv.pdf':('https://arxiv.org/pdf/0906.5304v1','d56cf60406732e2db5203902c35e2d960f9cc8aa6b5f584e947e8b6b9dece09c'),
'h_i_trc_SH95-caseB.dat':('atomic_data/','7b3217af0b450c424e3f1d948f010cdd4c8688f7315e9d16581ebedc209c7de1'),
'he_ii_trc_SH95-caseB.dat':('atomic_data/','2a7ef7aa12e0785c1ff077bd1a77a8dc6aca6d616f94006c6c2cbd8b85b91aac'),
'h_i_rec_SH95.fits':('atomic_data_fits/','7a8290a8e34a50afc1d72d5dc88c4b50701659a0d2f7d5db474f613076e94d22'),
'he_ii_rec_SH95.fits':('atomic_data_fits/','798f38646be61942eb01820c3c6be7f0a3f8eaa1744c7f1acacfb19cd048e7a8')}

def get(name):
    path=Path(name)
    uri,digest=FILES[name]
    if not path.exists():
        url=uri if uri.startswith('https://') else BASE+uri+name
        with urlopen(url,timeout=45) as f:data=f.read(4000000)
        if hashlib.sha256(data).hexdigest()!=digest:raise ValueError(name)
        with path.open('xb') as f:f.write(data)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:raise ValueError(name)
    return path

def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.9g') if isinstance(v,(float,np.floating)) else v
                        for k,v in r.items()})

def observations():
    with pymupdf.open(get('hv.pdf')) as doc:
        t=doc[7].get_text().splitlines()
        z=doc[6].get_text().splitlines()
        text=doc[9].get_text()
    assert '1.4×1041 erg' in text and 'one in 12.2 recombinations' in text
    assert t[t.index('4861')+2]=='1.00'
    def ratio(rest):
        i=t.index(rest)
        return np.array([float(x) for x in t[i+2].split(' ± ')])
    # Treat each entry as labelled. The oxygen blend has a typographical
    # issue in the printed rest wavelengths but only the group flux is used.
    metals=['3346','3426','3736+3729','3869','4363','5007','6300','6583','6717','6731','9069','9532']
    zones=z[z.index('13-16')-1:z.index('Nucleus')]
    assert len(zones)==36
    values=[float(zones[9*i+7]) for i in range(4)]
    return ratio('4686'),np.array([ratio(k) for k in metals]),np.array(values)

@lru_cache(maxsize=None)
def coefficients(ion,transition,density=100):
    lines=get(ion+'_trc_SH95-caseB.dat').read_text().splitlines()
    assert 'case b' in ' '.join(lines).lower()
    d=np.fromstring(lines[0],sep=' ')
    t=np.fromstring(lines[1],sep=' ')
    grid=np.array([np.fromstring(s,sep=' ') for s in lines[2:2+len(t)]])
    n=list(d).index(density)
    with fits.open(get(ion+'_rec_SH95.fits'),memmap=False) as f:
        table=f[1].data
        assert 'Storey' in f[1].header['SOURCE']
        keep=np.isin(t,table['TEMP'][n])
        t,grid=t[keep],grid[keep]
        assert np.all(table['TEMP'][n]==t) and np.all(10**table['DENS'][n]==density)
        j=table[transition][n].astype(float)
    return t,j,grid[:,n]

def energies(T=13500,density=100,mode='log'):
    # erg per net Case B recombination in the selected line
    def em(ion,line):
        t,j,a=coefficients(ion,line,density)
        assert np.min(T)>=min(t) and np.max(T)<=max(t)
        def interp(x):
            if mode=='linear':return np.interp(T,t,x)
            return np.exp(np.interp(np.log(T),np.log(t),np.log(x)))
        return interp(j)/interp(a)
    return em('h_i','4_2'),em('he_ii','4_3')

if __name__=='__main__':
    print(observations())
    print(energies())
