"""Reproduce the shareable timing table and exclusion counts without catalogue rows."""
from collections import Counter
import csv, io, sys
from pathlib import Path

def check(name, rows):
    buf = io.StringIO()
    csv.writer(buf, lineterminator='\n').writerows(rows)
    data = buf.getvalue().encode()
    file = Path(name+'.csv')
    if sys.argv[1:]==['--create']:
        with file.open('xb') as f:
            f.write(data)
    if file.read_bytes()!=data:
        raise ValueError('Mismatch in '+name)
    print(name,len(rows)-1,'rows agree')

columns='policy trial block seq move_utc track_utc start_utc stop_utc change_s required_s'.split()
rows=[['target_index']+columns]
aliases={}
with open('results/holdout.csv') as stream:
    for row in csv.DictReader(stream):
        alias=aliases.setdefault(row['source_id'],len(aliases)+1)
        rows.append([alias]+[row[k] for k in columns])
check('schedule_times',rows)
counts=Counter()
for file in ['excluded','wide_excluded']:
    with open('results/'+file+'.csv') as stream:
        counts.update((file,x['split'],x['reason']) for x in csv.DictReader(stream))
check('exclusion_counts',[['table','split','reason','count']]+[list(k)+[v] for k,v in sorted(counts.items())])
