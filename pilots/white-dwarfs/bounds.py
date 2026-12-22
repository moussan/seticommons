"""One-sided tests of an Fe–Cr–Ni benchmark. All input ratios are by atom count."""
from pathlib import Path
from collections import Counter
from math import isfinite, exp
import csv, json

FE,CR,NI = 55.845,51.9961,58.6934
REF = {"Cr":(18/CR)/(74/FE), "Ni":(8/NI)/(74/FE)}

def number(v):
    try:
        n = float(v)
        if isfinite(n): return n
    except (TypeError,ValueError):
        pass
    return None

def observation(r,el):
    name = "log("+el+"/H(e))"
    x,e = number(r[name]),number(r[name+"e"])
    if x is None or e is None or (e<=0 and e!=-1): return ("missing",None,None)
    return ("limit" if e==-1 else "detection",x,max(0,e))

def observations(r):
    return {el:observation(r,el) for el in ("Fe","Cr","Ni","O","S")}

def rank(r):
    o = observations(r)
    return (o["Cr"][0]!="detection",o["Ni"][0]!="detection",
            -sum(o[x][0]!="missing" for x in ("O","S")),
            o["Fe"][2]+o["Cr"][2],int(r["record"]))

def upper_ratio(o,x,y,k):
    # A reported limit is already an upper bound. The denominator must be detected.
    if o[x][0]=="missing" or o[y][0]!="detection": return None
    return 10**(o[x][1]-o[y][1]+k*(o[x][2]+o[y][2]))

def transfer(r,x,model):
    if model=="fresh": return 1.
    a,b = number(r["Sinking_time_Fe"]),number(r["Sinking_time_"+x])
    if a is None or b is None or min(a,b)<=0: return None
    if model=="steady": return b/a
    if model=="recent": return exp(min(0.,1-a/b))
    raise ValueError(model)

def cap(r,model="fresh",k=0,stress=1):
    o = observations(r)
    terms = []
    for x,benchmark in REF.items():
        ratio = upper_ratio(o,x,"Fe",k)
        scale = transfer(r,x,model)
        if ratio is not None and scale:
            terms.append(stress*ratio/(benchmark*scale))
    return min(1.,min(terms)) if terms else None

def result(r):
    o = observations(r)
    row = {h:r[h] for h in ("source_id","record","Star","Paper","T_eff","atmosphere")}
    for x in ("Cr","Ni","O","S"):
        row[x+"_type"] = o[x][0]
    for x in REF:
        row[x+"_Fe"] = upper_ratio(o,x,"Fe",0)
        row[x+"_Fe_high"] = upper_ratio(o,x,"Fe",2)
    row["u0"] = cap(r)
    row["u2"] = cap(r,k=2)
    row["u_stress"] = cap(r,k=2,stress=2)
    row["u_steady"] = cap(r,"steady",2)
    row["u_recent"] = cap(r,"recent",2)
    joint = all(o[x][0]=="detection" for x in REF)
    row["both_detected"] = joint
    row["metal_window"] = joint and all(.5<=row[x+"_Fe"]/REF[x]<=2 for x in REF)
    carrier = [upper_ratio(o,x,"Cr",2) for x in ("O","S")]
    row["OS_Cr_high"] = sum(carrier) if None not in carrier else None
    row["full_panel"] = joint and row["OS_Cr_high"] is not None
    row["lead"] = row["metal_window"] and row["full_panel"] and row["OS_Cr_high"]<2
    row["origin"] = r["origin"]
    return row

def counts(items):
    d = dict(objects=len(items))
    for col in ["u0","u2","u_stress","u_steady","u_recent"]:
        a = [x[col] for x in items if x[col] is not None]
        d[col] = [sum(v<.5 for v in a),len(a)]
    return d

def run():
    with open("pilot.csv",encoding="utf-8",newline="") as f: rows = list(csv.DictReader(f))
    cool = [r for r in rows if 0<(number(r["T_eff"]) or 0)<20000]
    fe = [r for r in cool if observation(r,"Fe")[0]=="detection"]
    pool = [r for r in fe if observation(r,"Cr")[0]!="missing"]
    def size(rs): return [len(rs),len(set(x["source_id"] for x in rs))]
    used = {}
    for r in sorted(pool,key=rank): used.setdefault(r["source_id"],r)
    selected = sorted((result(r) for r in used.values()),key=lambda x:(x["u2"],x["source_id"]))
    assert all(0<=x['u0']<=x['u2']<=x['u_stress']<=1 for x in selected)
    with open("bounds.csv","w",newline="",encoding="utf-8") as f:
        w = csv.DictWriter(f,fieldnames=selected[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(selected)
    summary = dict(reference=REF,rows_then_ids=dict(pilot=size(rows),cool=size(cool),iron=size(fe),eligible=size(pool)),
                   all=counts(selected),
                   by_chromium={s:counts([x for x in selected if x["Cr_type"]==s]) for s in ("detection","limit")},
                   no_limits=counts([x for x in selected if x["Cr_type"]=="detection" and x["Ni_type"]!="limit"]),
                   ni_types=dict(Counter(x["Ni_type"] for x in selected)),
                   coverage={k:sum(x[k] for x in selected) for k in ("both_detected","metal_window","full_panel","lead")})
    Path("summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(summary)

if __name__ == "__main__":
    run()
