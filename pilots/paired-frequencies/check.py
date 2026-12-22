"""Post-plan sensitivity and independent scalar calculation of the primary result."""
import csv, itertools, math, random, statistics as st
from collections import defaultdict
from pathlib import Path

def read(path):
    with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def score(a):
    z=[v-st.mean(a) for v in a]
    # Equal to the mean squared pair-center residual divided by population variance.
    w=sum(v*v for v in z)/len(z)
    choices=[]
    for shift in (0,1):
        pairs=list(zip(z[shift::2],z[shift+1::2]))
        if len(pairs)>1:choices.append(sum((x+y)**2 for x,y in pairs)/(4*len(pairs)*w))
    return min(choices)
assert score([-1,1,3,-3])==0
assert abs(score([0,1,2,3])-0.8)<1e-10
rows=read('chime.csv')
by_name=defaultdict(list)
for r in rows:
    if (r['repeater_name']!='-9999' and r['sub_num']=='0'
            and 400<=float(r['peak_freq'])<=800):
        by_name[r['repeater_name']].append((float(r['mjd_inf']),r['tns_name'],
                                            1e6/float(r['peak_freq'])**2,int(r['excluded_flag'])))
assert sum(map(len,by_name.values()))==60
selected={k:sorted(v) for k,v in by_name.items() if len(v)>=4}
assert set(selected)=={'FRB20180814A','FRB20180916B'}
a,b=[[row[2] for row in selected[k]] for k in sorted(selected)]
assert [len(a),len(b)]==[10,18]
obs=(score(a)+score(b))/2
primary=read('results.csv')[0]
assert abs(obs-float(primary['score']))<1.e-12
short=[row[2] for row in selected['FRB20180814A'] if row[3]==0]
assert len(short)==7
value=(score(short)+score(b))/2
assert abs(value-float(next(r for r in read('results.csv') if r['test']=='flag_zero')['score']))<1.e-12
allseven=[(score(v)+score(b))/2 for v in itertools.combinations(a,7)]
print('Flagged removal. Score and number as high among 120 choices',value,sum(t>=value-1.e-12 for t in allseven))
print('Median after removing three from the first source',st.median(allseven))
# Exact derivation of the single-alignment mean under random ordering.
for n in (10,18):
    print('Expected normalized score before choosing alignment',n,(n-2)/(2*(n-1)))
def simulate():
    rng=random.Random(417)
    # Center and standardize once so that reordering leaves the moments unchanged.
    scaled=[]
    for seq in [a,b]:
        mu,sd=st.mean(seq),st.pstdev(seq)
        scaled.append([(v-mu)/sd for v in seq])
    def trial(x):
        rng.shuffle(x)
        return min(sum((x[j]+x[j+1])**2 for j in range(i,len(x)-1,2))/(4*((len(x)-i)//2)) for i in [0,1])
    count=0
    for _ in range(99999):
        count+=sum(map(trial,scaled))/2<=obs+1e-12
    tail=(count+1)/100000
    assert abs(tail-float(primary['lower_tail']))<.007
    print('Independent permutation check',tail)
simulate()
