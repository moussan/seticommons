"""Optional GET-only retrieval of the five named public inputs into a new cache."""
from pathlib import Path
import json, shutil, sys, urllib.request
sources = json.loads(Path('replay/sources.json').read_text())
names = {'gcs':'gcs','sou':'sou','hg':'hg.tsv','radial_rows':'radial_rows.csv','matched_axes':'matched_axes.csv'}
if sys.argv[1:] != ['--online'] or set(sources)!=set(names):
    raise SystemExit('Run from the study root with --online after inspecting replay/sources.json')
out=Path('../cache')
out.mkdir(exist_ok=True)
for k,name in names.items():
    path=out/name
    if path.exists():
        continue
    url=sources[k]['url']
    if not url.startswith(('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?', 'https://seticommons.org/files/')):
        raise ValueError(k)
    tmp=out/(name+'.partial')
    with urllib.request.urlopen(url,timeout=240) as r, tmp.open('wb') as f:
        shutil.copyfileobj(r,f)
    tmp.replace(path)
print('Run python3 restore.py ../cache to check input projections before analysis.')
