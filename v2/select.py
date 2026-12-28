from urllib.request import urlopen
import xml.etree.ElementTree as ET
from pathlib import Path
import hashlib,sys
excluded=set(map(int,Path('excluded-v1.txt').read_text().split()))|{5794240,11853905}
strata=[]
for d in range(45,121,5):
    u=f'https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=kepler/public/lightcurves/{d:04d}/&delimiter=/&max-keys=500'
    fp=Path('prefixes',f'{d:04d}.xml')
    if '--online' in sys.argv:
        fp.parent.mkdir(exist_ok=True)
        fp.write_bytes(urlopen(u,timeout=30).read())
    rows=[int(e.text.split('/')[-2]) for e in ET.fromstring(fp.read_bytes()).findall('{*}CommonPrefixes/{*}Prefix')]
    assert len(rows)>=100
    strata.append(sorted([k for k in rows if k%499 not in (11,13,17,19,23,29,31) and k not in excluded],key=lambda k:hashlib.sha256(f'occ2-{k}'.encode()).digest())[:18])
ids=[k for block in zip(*strata) for k in block]
assert len(set(ids))==288
raw=(''.join(f'{k} {"hold" if i//16%2 else "train"}\n' for i,k in enumerate(ids)))

assert hashlib.sha256(raw.encode()).hexdigest()=='68d8d997f982c2871a77f6fd09b158ceef8736844e6fc1b724db1fe0ecdd0a15','selection drift'
Path('selection.txt').write_text(raw)
prior=set(map(int,Path('excluded-v1.txt').read_text().split())) | set(ids)
for f in ['controls.txt','diagnostic.txt']:
    prior.update(int(row.split()[0]) for row in Path(f).read_text().splitlines())
all_ids=''.join(str(k)+'\n' for k in sorted(prior))
assert hashlib.sha256(all_ids.encode()).hexdigest()=='9be36b46621701cf6a2f2f855bf3a0675ed4df9138ba103e18465a6da5a24ae0','exclusion drift'
Path('../v3/exclude.txt').write_text(all_ids)
print('Verified',len(ids),'ordered candidates and',len(prior),'excluded targets')
