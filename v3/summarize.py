from statistics import mean
import csv,math,random,itertools
def read(n):
    with open(n+'.csv') as f:return list(csv.DictReader(f))
def write(n,rows):
    with open(n+'.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader()
        for row in rows:w.writerow({k:format(v,'.10g') if type(v)==float else v for k,v in row.items()})
def num(r,x):return int(r[x])
def sums(rs,x):return sum(num(r,x) for r in rs)
def main():
    rng=random.Random(39381)
    p=read('pairs');cohort={r['kic']:r for r in read('manifest')}
    out=[];rates=[];check=[]
    for r in read('plan')+read('extra'):
        k=r['kic'];meta=cohort[k]
        if meta['status']!='keep':continue
        rows=[x for x in p if x['kic']==k]
        group=r['type'] if r['type'] in ('planet','additional') else 'exploratory'
        item=dict(kic=k,koi=r['koi'],group=group,width=r['width'],band=r['band'],crowd=meta['crowd'],channel=meta['channel'])
        valid=[x for x in rows if num(x,'paired')]
        for tier,sub in [('eligible',valid),('scheduled',rows)]:
            n=len(sub)
            vals={x:sums(sub,x) for x in ['obs','expected','physical','negative']}
            out.append(dict(**item,tier=tier,n=n,**vals,real_only=sum(num(x,'obs')>num(x,'expected') for x in sub),sim_only=sum(num(x,'obs')<num(x,'expected') for x in sub)))
            if n:
                vals={x:z/n for x,z in vals.items()}
                rates.append(dict(**item,tier=tier,n=n,**vals,delta=vals['obs']-vals['expected'],alt_delta=vals['obs']-vals['physical']))
        z=dict(**item,scheduled=len(rows),eligible=len(valid))
        for prefix in ['','off_']:
            z[prefix+'flagged']=sum(num(x,prefix+'quality')==1 for x in rows)
            z[prefix+'missing_time']=sum(num(x,prefix+'quality')<0 for x in rows)
            z[prefix+'near']=sums(rows,prefix+'near')
            z[prefix+'core']=sums(rows,prefix+'core')
        z['miss_lt4']=sum(not num(x,'obs') and num(x,'low')<4 for x in valid)
        z['miss_other']=sum(not num(x,'obs') and num(x,'low')>=4 for x in valid)
        check.append(z)
    write('stars',out);write('quality',check)
    summary=[]
    for group,tier,width,band in itertools.product(['planet','exploratory','additional'],['eligible','scheduled'],['all','short','long'],['all','near','deep']):
        rr=[r for r in rates if r['group']==group and r['tier']==tier and width in ('all',r['width']) and band in ('all',r['band'])]
        n=len(rr);z=dict(group=group,tier=tier,width=width,band=band,stars=n,pairs=sum(r['n'] for r in rr))
        for name in ['obs','expected','physical','negative','delta','alt_delta']:
            z[name]=mean(r[name] for r in rr) if rr else ''
        for name in ['obs','delta']:
            if n>=3:
                v=[r[name] for r in rr]
                b=sorted(sum(rng.choices(v,k=n))/n for _ in range(20000))
                z[name+'_lo'],z[name+'_hi']=b[499],b[19499]
            else:z[name+'_lo']=z[name+'_hi']=''
        summary.append(z)
    write('summary',summary)
if __name__=='__main__':main()
