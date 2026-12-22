"""Stress the digitization and repeated observations that determine the minimum."""
import numpy as np
from budget import x,u,p,l,D,F,write
from extract import power

assert len(l)==403
rows=[]


def case(name,L=l,P=p,which=np.ones(len(x),dtype=bool)):
    src=np.interp(x[which],L,P,period=360)
    room=src-u[which]/.2
    rows.append([name,len(src),min(room),sum(room<D),min(room/src),sum(room<F*src)])


case('base')
case('offset_minus10GW',l,p-10)
case('offset_plus10GW',l,p+10)
case('darker_ink',*power(100))
case('lighter_ink',*power(55))
case('no_seam',which=(x>=min(l)) & (x<=max(l)))
for i in range(0,360,30):
    case(f'omit_{i:03d}',which=(x<i) | (x>=i+30))
write('audit','case samples fixed_cap_GW fixed_failures fraction_cap fraction_failures',rows)
