"""Check derived results, the arithmetic of the null model and optional cross-checks."""
import csv, json, math, sys, hashlib
from pathlib import Path
from bounds import observation, observations, result, cap, REF, FE, NI, CR, transfer

def load(name):
    with open(name,encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))

def close(x,y):
    return math.isclose(float(x),float(y),abs_tol=1e-11)

a = load("bounds.csv")
s = json.loads(Path("summary.json").read_text())
p = json.loads(Path("partition.json").read_text())
extra=json.loads(Path("sensitivity.json").read_text())
assert p["pilot_ids"]==892 and p["reserved_ids"]==477
assert len(a)==len(set(r['source_id'] for r in a))==37
assert all(int(hashlib.sha256(r["source_id"].encode("ascii")).hexdigest(),16)%3 for r in a)
assert s['all']['u0']==[33,37] and s['all']['u2']==[25,37] and s["all"]["u_stress"]==[13,37]
assert all(s['all'][x]==[12,21] for x in ("u_steady","u_recent"))
assert s['by_chromium']['detection']['u2']==[23,31] and s['by_chromium']['limit']['u2']==[2,6]
assert sum(float(r["Cr_Fe_high"])/REF['Cr']<.5 for r in a)==25
assert s['coverage']==dict(both_detected=15,metal_window=0,full_panel=6,lead=0)
assert extra['changes']==['LHS 2534','Ton 345']
assert extra['all_eligible_rows_exclude']==24 and extra['any_eligible_row_excludes']==26
assert min(float(r['OS_Cr_high']) for r in a if r['full_panel']=='True')>303
assert len([r for r in a if r['full_panel']=='True'])==6
# Doyle et al. (2023), Table 3. Gaia J1922+4709.
g=next(r for r in a if r['Star']=='Gaia J1922+4709')
assert close(g['u2'],10**(-8.30+.30+5.88+.30)/REF['Cr'])
# Independent stoichiometric check with 18 g of Cr.
c=extra['control']
assert close(c['chromite_fe']/FE,(18/CR)/2)
assert close((c['sulfur_mass']/32.06)/(18/CR),2.)
assert close((c['oxygen_mass']/15.999)/(18/CR),2.)
assert close(8/(8+74-c['chromite_fe']),c['metal_ni_fraction'])
assert sum(int(z['draws']) for z in load('simulations.csv'))==320000
sim=[x for x in load("simulations.csv") if x["error_dex"]=="0.15"]
assert [int(z['joint_lead']) for z in sim]==[0,0,0,13,1584,5704,7350,1]
# Test inputs independent of catalog errors.
base = dict(source_id="test",record="1",Star="test",Paper="test",T_eff=9500,atmosphere='H',origin='')
for el,ratio in dict(Fe=1,Cr=REF['Cr'],Ni=REF['Ni'],O=.0001,S=.0001).items():
    base[f'log({el}/H(e))'] = -7+math.log10(ratio)
    base[f'log({el}/H(e))e'] = .05
    base['Sinking_time_'+el] = 100
assert result(base)['lead']
tmp=base.copy()
tmp['log(S/H(e))e']=0
assert not result(tmp)['full_panel'] and not result(tmp)['lead']
tmp['log(Cr/H(e))e']=-1
assert observation(tmp,'Cr')[0]=='limit' and not result(tmp)['both_detected']
tmp['log(Cr/H(e))e']=.05
tmp['log(Cr/H(e))']-=1
assert close(cap(tmp),.1)
tmp['Sinking_time_Cr']=50
assert close(cap(tmp,'steady'),.2) and close(cap(tmp,'recent'),math.e*.1)
tmp['Sinking_time_Cr']=200
assert close(cap(tmp,'recent'),.1)
tmp['Sinking_time_Cr']=tmp['Sinking_time_Ni']=''
assert cap(tmp,'recent') is None
if '--audit' in sys.argv:
    byid = {r['source']:r for r in load("audit_results.csv")}
    assert len(byid)==len(a)
    for r in a:
        q=byid[r['source_id']]
        assert int(r['record'])==1+int(q['index0'])
        for x,y in [('u0','fresh_r'),('u2','fresh_high'),('u_stress','fresh_stress'),('u_steady','ss_high'),('u_recent','pkt_high'),('OS_Cr_high','carrier')]:
            if not r[x]: assert not q[y]
            else: assert close(r[x],q[y])
    print('Independent calculation agrees on all selected rows, caps and carrier tests.')
print('All results and constructed examples passed.')
