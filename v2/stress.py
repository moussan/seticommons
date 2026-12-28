from infer import *
# Post hoc stress case. Keep all hosts in the denominator but assign zero
# detection probability to every duration below three hours.
def stress():
    rows=read('long_only')
    y=len(read('flagged'));out=[]
    for scale in [1.,.75]:
        subset=[r for r in rows if float(r['scale'])==scale]
        for model in ['independent','season']:
            weights=[1-.75**j if model=='independent' else .25*(j>0) for j in range(6)]
            for orient in ['transit','isotropic']:
                q=[];low=[]
                for r in subset:
                    h=[int(r['m'+str(j)]) for j in range(6)]
                    assert sum(h)==int(r['n'])==8192
                    z=float(r['pgeo']) if orient=='isotropic' else 1
                    a=sum(x*w for x,w in zip(h,weights))/sum(h)
                    rad=max(weights)*math.sqrt(math.log(len(subset)/.01)/(2*sum(h)))
                    q.append(z*a);low.append(z*max(0,a-rad))
                out.append((scale,model,orient,len(q),sum(q),sum(low),upper(low,y),need(low,y)))
    write('stress','scale model orientation n exposure lower_exposure upper_safe extra_if_retained',out)
if __name__=='__main__':stress()
