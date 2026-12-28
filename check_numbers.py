"""Read every declared number from regenerated products."""
from pathlib import Path
import csv, json, math

def rows(name):
    with open('results/'+name+'.csv') as stream:
        return list(csv.DictReader(stream))

def cell(name, field, **keys):
    row, = [r for r in rows(name) if r['split']=='test' and all(r[k]==str(v) for k,v in keys.items())]
    return float(row[field])

out={'test_route_'+p+'_count':sum(r['policy']==p for r in rows('holdout')) for p in 'ABC'}
for name,alpha,floor in [('log',1,10**11),('steep',2,10**9)]:
    sel=dict(alpha=alpha,floor_W=floor,stress='base')
    for mode in ('flat','route'):
        out[f'{name}_{mode}_BC_r50']=cell('crossings','attain_p50',mode=mode,pair='B-C',**sel)
    out[name+'_paired_shift']=cell('shift','relative_p50',against='flat',**sel)
    for field in ('mc025','mc975','shift_p50'):
        condition='remove_yield' if field=='shift_p50' else 'as_scheduled'
        key=condition+'_'+field
        out[name+'_test_'+key]=cell('precision_summary',field,alpha=alpha,condition=condition)
out['test_log_BC_042_per_million_h']=1e6*cell('rates','p50',alpha=1,floor_W=10**11,stress='base',mode='route',r=.42,metric='B-C')
out['steep_noisy_route_attainable']=cell('crossings','n_attain',alpha=2,floor_W=10**9,stress='noisy',mode='route',pair='B-C')
out['steep_test_repartition_no_switch']=cell('retro_summary','route_none_either',alpha=2,Wolf='all')
out['log_test_repartition_shift']=cell('retro_summary','shift_p50',alpha=1,Wolf='all')
checks=json.loads(Path('declared.json').read_text())
assert len(out)==len(checks)
for r in checks:
    assert math.isclose(out[r['name']],r['value'],rel_tol=0,abs_tol=r['tolerance']),r
print(json.dumps(out,indent=2))
