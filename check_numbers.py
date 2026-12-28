"""Read primary and adverse comparisons from the two regenerated table sets."""
import csv, json

def cell(path,field,**selector):
    with open(path+'.csv') as f:
        row, = [r for r in csv.DictReader(f) if all(r[k]==str(v) for k,v in selector.items())]
    return float(row[field])

values={}
for key in ('independent','season','difference'):
    values['recovery_'+key]=cell('v2/bootstrap','mean',quantity=key)
for field in ('lower','upper'):
    values['difference_'+field]=cell('v2/bootstrap',field,quantity='difference')
for model in ('independent','season'):
    for orient in ('transit','isotropic'):
        values[model+'_'+orient+'_upper']=cell('v2/results','upper_safe',area=.01,period=20,scale=1,model=model,orientation=orient)
values['stress_upper']=cell('v3/stress_check','upper_aligned',scale=.75,rho=.1,min_hours=3)
for mode in ('fixed','recalibrated'):
    values[mode+'_extra']=int(cell('v3/forecast_check','extra',mode=mode))
for group in ('planet','additional'):
    for field in ('obs','expected','negative'):
        values[group+'_'+field]=cell('v3/summary',field,group=group,tier='eligible',width='all',band='all')
values['short_deep_delta']=cell('v3/summary','delta',group='planet',tier='eligible',width='short',band='deep')
print(json.dumps(values,indent=2))
