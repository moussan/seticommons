"""Test one fixed seven-event timing hypothesis, using only KOI numbers below 200."""
import csv, json, math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from fetch import get

WORD=np.array([0.,1,1,-1,1,-1,-1])
B=19999
def read(name):
    with open(name,encoding='utf8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t' if name.endswith('tsv') else ','))
def save(name,rows):
    with open(name,'w',newline='',encoding='utf8') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
def key(x):
    return int(round(100*float(x.strip().lstrip('K'))))
def val(x):
    return float(x.strip() or 'nan')
def design():
    data=read('timing.tsv')
    catalog=read('geometry.csv')
    host={key(r['KOI']):r for r in read('hosts.tsv')}
    assert len(host)==139 and sum(int(r['Nt']) for r in host.values())==len(data)
    assert max(key(r['kepoi_name']) for r in catalog)<20000 and max(host)<20000
    by_num=Counter(key(r['KOI']) for r in data)
    assert by_num=={k:int(v['Nt']) for k,v in host.items()}
    freq=Counter((key(r['KOI']),int(r['N'])) for r in data)
    cnt=Counter(geometry_rows=len(catalog),timing_rows=len(data),timing_kois=len(host))
    streams=defaultdict(lambda:defaultdict(list))
    for r in data:
        k,n=key(r['KOI']),int(r['N'])
        if freq[k,n]>1:
            cnt['duplicate_rows']+=1
            continue
        y,s=val(r['O-C']),val(r['e_O-C'])
        if (r['f_O-C'].strip() or int(r['Out']) or int(r['Over']) or
            not np.isfinite([y,s]).all() or s<=0):
            cnt['bad_timing_rows']+=1
            continue
        cnt['good_timing_rows']+=1
        streams[k][n//7].append((n,y,s))
    chosen={}
    eligible=[]
    for r in catalog:
        k=key(r['kepoi_name'])
        star=int(r['kepid'])
        if r['koi_disposition'] not in ('CONFIRMED','CANDIDATE'):continue
        cnt['candidate_or_confirmed']+=1
        if r['koi_fittype'] not in ('LS','LS+MCMC','MCMC'):continue
        m,radius,rho,b,ratio,p,dur=[val(r['koi_'+x]) for x in
                                      ('smass','srad','srho','impact','ror','period','duration')]
        if not (m>0 and radius>0 and rho>0 and 0<=b<=.8 and 0<ratio<.15 and p>0 and 0<dur<2.4*p):continue
        q=1.408*m/radius**3/rho
        match=7/1.5<=q<=7*1.5
        cnt['valid_geometry']+=1
        cnt['density_matches']+=int(match)
        groups=[np.array(sorted(g)) for i,g in sorted(streams[k].items()) if len(g)>=5]
        if k not in host:state='no timing table'
        elif int(host[k]['KIC'])!=star:state='different host'
        elif abs(float(host[k]['Per'])/p-1)>.001:state='period mismatch'
        elif len(groups)<8:state='too few cycles'
        else:state='eligible'
        info=dict(koi=f'{k/100:.2f}',kic=star,period_d=p,density_ratio=q,match=match,
                  cycles=len(groups),used_events=sum(map(len,groups)),status=state)
        eligible.append(info)
        cnt[state]+=1
        if state=='eligible':
            if star not in chosen or (not match,k)<chosen[star][0]:
                chosen[star]=((not match,k),info,groups)
    for _,info,_ in chosen.values():info['status']='selected'
    cnt['tested_hosts']=len(chosen)
    cnt['tested_matches']=sum(int(v[1]['match']) for v in chosen.values())
    save('coverage.csv',eligible)
    return sorted(chosen.values(),key=lambda t:t[0][1]),cnt

def project(group):
    n,y,s=group.T
    digit=n.astype(int)%7
    shifted=WORD[(digit[:,None]+np.arange(7))%7]
    angles=2*np.pi*digit[:,None]*np.arange(1,4)/7
    columns=np.column_stack([y,shifted,np.cos(angles),np.sin(angles)])/s[:,None]
    nuisance=np.column_stack((np.ones(len(n)),digit-3))/s[:,None]
    basis,_=np.linalg.qr(nuisance)
    return columns-basis@(basis.T@columns)

def model(info,groups):
    # Columns represent the real timings and 42 fixed injections.
    tests=[(0,0)]+[(a,j) for amp in (1,5,10) for a in (amp,-amp) for j in range(7)]
    aa,jj=np.array(tests).T
    proj=[project(g) for g in groups]
    mid=len(groups)//2
    train=np.vstack(proj[:mid])
    def obs(a):
        return a[:,0,None]+aa*a[:,1+jj]
    y=obs(train)
    x=train[:,1:8]
    den=(x*x).sum(axis=0)
    num=x.T@y
    phase=np.argmax(num**2/den[:,None],axis=0)
    coef=(num/den[:,None])[phase,np.arange(len(tests))]
    validation=proj[mid:]
    late=np.vstack(validation)
    def improvement(x,y):
        return (2*(x*y).sum(axis=0)-(x*x).sum(axis=0))
    sins=[]
    for i in range(3):
        xy=[8+i,11+i]
        pars=np.linalg.lstsq(train[:,xy],y,rcond=None)[0]
        sins.append(improvement(late[:,xy]@pars,obs(late)))
    alt=np.max(sins,axis=0)
    # For each late block, precompute its score at all seven cyclic rotations.
    pieces=[]
    for a in validation:
        t=a[:,1:8]
        pieces.append(2*(t.T@obs(a))*coef - (t*t).sum(axis=0)[:,None]*coef**2)
    pieces=np.array(pieces)
    score=pieces.sum(axis=0)[phase,np.arange(len(tests))]
    assert np.allclose(score,improvement(late[:,1+phase]*coef,obs(late)))
    rng=np.random.default_rng(20261221+info['kic'])
    shifts=rng.integers(0,7,size=(B,len(validation)),dtype=np.int16)
    # The same random rotations calibrate all injections on a given host.
    out=[]
    for i,(a,j) in enumerate(tests):
        null=pieces[np.arange(len(validation)),(shifts+phase[i])%7,i].sum(axis=1)
        ge=np.count_nonzero(null>=score[i]-1e-10*max(1,abs(score[i])))
        out.append(dict(injected_min=a,injected_phase=j,phase=int(phase[i]),amplitude_min=coef[i],
                        delta_chi2=score[i],best_sine=alt[i],ge=int(ge),p=(1+ge)/(B+1)))
    return out

def main():
    get()
    hosts,stats=design()
    real,inj=[],[]
    for _,info,groups in hosts:
        for row in model(info,groups):
            passes=bool(row['delta_chi2']>max(0,row['best_sine']) and row['p']*len(hosts)<=.05)
            if row['injected_min']:
                exact=bool(row['injected_phase']==row['phase'] and row['amplitude_min']*row['injected_min']>0)
                inj.append(dict(koi=info['koi'],**row,timing_pass=passes,exact_recovery=passes and exact))
            else:
                real.append(dict(**info,**row,timing_pass=passes,lead=passes and info['match']))
    save('observed.csv',real)
    sums=[]
    for amp in (1,5,10):
        for name,subset in [('all',real),('density_match',[r for r in real if r['match']])]:
            ids={r['koi'] for r in subset}
            cases=[r for r in inj if r['koi'] in ids and abs(r['injected_min'])==amp]
            sums.append(dict(group=name,minutes=amp,trials=len(cases),
                             passes=sum(r['timing_pass'] for r in cases),
                             exact=sum(r['exact_recovery'] for r in cases)))
    save('injections.csv',sums)
    stats['cycles_used']=sum(r['cycles'] for r in real)
    stats['events_used']=sum(r['used_events'] for r in real)
    stats['timing_pass']=sum(r['timing_pass'] for r in real)
    stats['leads']=sum(r['lead'] for r in real)
    stats['duplicate_rows']+=0
    Path('summary.json').write_text(json.dumps(dict(stats),indent=2)+'\n')
    print(dict(stats))
if __name__=='__main__':main()
