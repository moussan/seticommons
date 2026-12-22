"""Verify the manually entered values against the versioned HTML. No paper is distributed."""
import csv, re
from pathlib import Path
from urllib.request import urlopen

article='https://arxiv.org/html/2509.02128v1'
with urlopen(article,timeout=45) as response:
    html=response.read(4_500_000).decode()
def cell(label):
    td=re.search(r'<td id="'+re.escape(label)+r'"[^>]*>(.*?)</td>',html,re.S)
    if not td:raise ValueError('HTML changed at '+label)
    t=re.sub(r'<math[^>]*alttext="([^"]+)"[^>]*>.*?</math>',r'\1',td[1],flags=re.S)
    return re.sub(r'<[^>]*>|\s+','',t)

with Path(__file__).with_name('inputs.csv').open() as f:
    rows=list(csv.DictReader(f))
assert len(rows)==6 and 'adopted 14.87' in html
for r in rows:
    index=1 if r['planet']=='b' else 2
    assert r['Tb_K']+r'\pm'+r['Tb_error_K']+'K'==cell(f"S1.T1.2.{15*index}.{int(r['model'])+1}")
    assert r['a_over_R']+r'\pm'+r['axis_error']==cell(f"S2.T4.2.{10*index}.2")
    assert '('+r['Teff_K']+','+r['Teff_error_K']+'^{2})K' in cell('S2.T1.2.5.2')
print('All six input rows match the paper.')
