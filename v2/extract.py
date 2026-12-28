from pathlib import Path
import math,struct,csv
def header(buf,offset):
    h={}
    while True:
        assert offset+80<=len(buf)
        card=buf[offset:offset+80].decode()
        offset+=80
        if card[:8].strip()=='END':return h,(offset+2879)//2880*2880
        if card[8]=='=':h[card[:8].strip()]=card[10:].split('/')[0].strip().strip("'").strip()
def unpack(k):
    b=Path('data',k+'.fits').read_bytes()
    h,i=header(b,0)
    a,i=header(b,i)
    assert h['KEPLERID']==k and h['QUARTER']=='5' and h['NAXIS']=='0'
    assert [a['TFORM'+str(j)] for j in range(1,11)]==list('DEJEEEEEEJ')
    assert [a['TTYPE'+str(j)] for j in (1,3,4,10)]==['TIME','CADENCENO','SAP_FLUX','SAP_QUALITY']
    assert not any(key.startswith(('TSCAL','TZERO')) for key in a)
    rows=[]
    for j in range(int(a['NAXIS2'])):
        t,c,f,q=struct.unpack_from('>d4xif20xi',b,i+j*int(a['NAXIS1']))
        if q==0 and math.isfinite(t) and math.isfinite(f) and f>0:rows.append((c,t,f))
    assert all(x[0]<y[0] and x[1]<y[1] for x,y in zip(rows,rows[1:]))
    return float(h.get('RADIUS') or 'nan'),float(h.get('LOGG') or 'nan'),float(a['CROWDSAP']),rows
