"""Post-plan diagnostic checks. No changes to participant selection or the lead rule."""
import csv, json, math, collections
from pathlib import Path
from bounds import REF, FE, CR, NI, number, observations, cap, observation, rank, result
from statistics import median

def history(row,age=1,reduce=1):
    # age measured in Fe e-folds. For independent reductions of X/Fe lifetime ratios,
    # the weakest upper constraint occurs at the smallest lifetime ratio.
    factors = []
    for x in REF:
        a,b = number(row["Sinking_time_Fe"]),number(row["Sinking_time_"+x])
        u = result(row)[x+"_Fe_high"]
        if u is None or not a or not b or min(a,b)<=0: continue
        d = max(0,a/(b*reduce)-1)
        if age is None and d>0: continue
        factors.append((u/REF[x])*math.exp((age or 0)*d))
    return min(1.,min(factors)) if factors else None

def evaluate(rows):
    groups = collections.defaultdict(list)
    for r in rows:
        if (0<(number(r['T_eff']) or 0)<20000 and observation(r,"Fe")[0]=="detection"
            and observation(r,"Cr")[0]!="missing"):
            groups[r['source_id']].append(r)
    picked = [min(pool,key=rank) for pool in groups.values()]
    spread = []
    for source, group in groups.items():
        a = [cap(r,k=2) for r in group]
        p = min(group,key=rank)
        spread.append([source,p["Star"],len(group),min(a),max(a),cap(p,k=2)])
    with open('alternates.csv','w',newline='',encoding='utf-8') as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(['source_id','name','eligible_rows','minimum_u2','maximum_u2','primary_u2'])
        w.writerows(spread)
    changes = [v[1] for v in spread if v[3]<.5<=v[4]]
    stats = dict(all_eligible_rows_exclude=sum(v[4]<.5 for v in spread),
                 any_eligible_row_excludes=sum(v[3]<.5 for v in spread),changes=changes,
                 multiple_choices=sum(v[2]>1 for v in spread))
    rr = [result(p) for p in picked]
    stats['median_u2'] = median(x['u2'] for x in rr)
    stats['minimum_carrier_ceiling'] = min(x['OS_Cr_high'] for x in rr if x['full_panel'])
    stats['largest_joint_Cr_Fe'] = max(x['Cr_Fe'] for x in rr if x['both_detected'])
    stats['largest_detected_Cr_Fe'] = max(x['Cr_Fe'] for x in rr if x['Cr_type']=='detection')
    stats['cr_alone_excluded'] = sum(x['Cr_Fe_high']<.5*REF['Cr'] for x in rr)
    stats['history'] = {}
    for scale in (1,.8):
        for age in (0,1,3,None):
            bounds = [history(r,age,scale) for r in picked]
            stats["history"][f"age_{age}_scale_{scale}"] = dict(excluded=sum(u is not None and u<.5 for u in bounds),
                                                        finite_test=sum(u is not None for u in bounds))
    return stats

def mixtures():
    O, S = 15.999,32.06
    # Lodders, Palme & Gail (2009), Table 3. CI abundances by mass in ppm.
    rock = {x:(mass/atomic)/(185000/FE) for x,mass,atomic in (
             ('O',459000,O),('S',53500,S),('Ni',10800,NI),('Cr',2650,CR))}
    # Exact mineral mimic. Hold Fe, Cr, Ni masses fixed in grams and add O or S.
    iron = (18/CR/2)*FE
    metal_ni = 8/(74-iron+8)
    b = rock['O']+rock['S']
    c = rock['Cr']
    thresholds = {}
    for err in (0,.05,.10,.15,.20):
        # (1-f)B*10^(4 err) < 2*((1-f)c + f*r_Cr)
        d = b*10**(4*err)-2*c
        thresholds[str(err)] = d/(d+2*REF["Cr"])
    out = dict(chromite_fe=iron,metal_ni_fraction=metal_ni,oxygen_mass=36*O/CR,sulfur_mass=36*S/CR,
               CI_by_number=rock,threshold_fe_fraction=thresholds)
    with open("dilution.csv","w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["alloy_fraction_of_Fe","alloy_fraction_by_mass","Cr_Fe","Ni_Fe","OS_Cr","OS_Cr_high_0.15dex"])
        for k in range(1001):
            frac=k/1000
            m=frac*.185/(.74*(1-frac)+frac*.185)
            cr,ni=[frac*REF[x]+(1-frac)*rock[x] for x in ("Cr","Ni")]
            os=(1-frac)*b/cr
            w.writerow([frac,m,cr,ni,os,os*10**.6])
    return out

if __name__ == "__main__":
    with open("pilot.csv",encoding="utf-8",newline="") as f: stats=evaluate(csv.DictReader(f))
    stats["control"]=mixtures()
    Path("sensitivity.json").write_text(json.dumps(stats,indent=2)+"\n")
    print(json.dumps(stats,indent=2))
