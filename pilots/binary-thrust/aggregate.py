"""Aggregate the equal-grid runs. A trial is a synthetic snapshot."""
import csv
from orbit import save, TARGET

with open('visibility.csv') as src:
    data = list(csv.DictReader(src))
rows = []
for fit in ('K17','A21'):
    for confined in ('0','1'):
        subset = [r for r in data if r['fit']==fit and r['confined']==confined
                  and float(r['acceleration_m_s2'])==TARGET and r['epochs']=='100']
        assert len(subset)==5 and all(r['views']=='256' for r in subset)
        def total(col):
            return sum(int(r[col]) for r in subset)
        n = total('within_1pc')
        row = [fit,confined,total('directions'),n]
        for kind, denom in [('3d', n),('projected', n*256)]:
            rates = [float(r['rate_'+kind]) for r in subset]
            row.extend([total('flags_'+kind),total('flags_'+kind)/denom,min(rates),max(rates)])
        rows.append(row)
save('sensitivity','fit confined directions epochs_inside flags_3d fraction_3d min_3d max_3d '
     'flags_projected fraction_projected min_projected max_projected',rows)
