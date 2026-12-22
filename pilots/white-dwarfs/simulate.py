"""Post-plan illustrative tests with complete, synthetic five-element panels."""
import math, random, csv, json
from pathlib import Path
from bounds import REF

def synthetic(rng, label, f, sig, rock, n=10000):
    if f is not None:
        mixture = {x:(1-f)*rock[x]+f*REF.get(x,0) for x in rock}
    else:
        # Split the chromium atoms equally between the two carrier minerals.
        mixture = {**REF,"O":REF["Cr"],"S":REF["Cr"]}
    rejected = matched = lead = 0
    for _ in range(n):
        fe = 10**rng.gauss(0,sig)
        cr,ni,o,s = [mixture[x]*10**rng.gauss(0,sig) for x in ("Cr","Ni","O","S")]
        x,y = cr/fe/REF["Cr"],ni/fe/REF["Ni"]
        rejected += min(x,y)*10**(4*sig)<.5
        if .5<=x<=2 and .5<=y<=2:
            matched += 1
            lead += (o+s)/cr*10**(4*sig)<2
    return label, f, sig, n, rejected, matched, lead

if __name__=="__main__":
    rock = json.loads(Path("sensitivity.json").read_text())["control"]["CI_by_number"]
    rng = random.Random(20261220)
    with open("simulations.csv","w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["source","alloy_fraction_of_Fe","error_dex","draws","half_excluded","metals_pass","joint_lead"])
        for sig in (.05,.10,.15,.20):
            for frac in (0,.50,.90,.95,.98,.99,.999,None):
                name = "CI_mix" if frac is not None else "equal_Cr_in_oxide_and_sulfide"
                w.writerow(synthetic(rng,name,frac,sig,rock))
