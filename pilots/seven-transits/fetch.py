"""Small public catalog extracts. Keep raw responses out of the repository."""
from pathlib import Path
import hashlib, json
from urllib.parse import urlencode
from urllib.request import urlopen

COLUMNS = ('kepid,kepoi_name,koi_period,koi_impact,koi_smass,koi_srad,koi_srho,'
           'koi_disposition,koi_duration,koi_model_snr,koi_ror,koi_fittype,'
           'koi_smass_err1,koi_smass_err2,koi_srad_err1,koi_srad_err2,koi_srho_err1,koi_srho_err2')
SQL = ("select "+COLUMNS+" from cumulative where kepoi_name < 'K00200.00' order by kepoi_name")
URLS = {
    'geometry.csv': 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode({'query':SQL,'format':'csv'}),
    'hosts.tsv': 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/225/9/table2&-out.max=unlimited&-out=KIC,KOI,Nt,Per&KOI=%3C200',
    'timing.tsv': 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/225/9/table3&-out.max=unlimited&-out=KOI,N,tn,O-C,e_O-C,f_O-C,Out,Over&KOI=%3C200'
}
def normalized(name,data):
    if name=='geometry.csv':
        return b'\n'.join(data.splitlines())+b'\n'
    # VizieR adds a new timestamp on every request. Keep all actual rows.
    rows=[s for s in data.splitlines() if s.strip() and not s.startswith(b'#')]
    if name=='hosts.tsv':
        assert rows[0].split(b'\t')==[b'KIC',b'KOI',b'Nt',b'Per']
    else:
        assert rows[0].split(b'\t')==[b'KOI',b'N',b'tn',b'O-C',b'e_O-C',b'f_O-C',b'Out',b'Over']
    assert rows[2].startswith(b'----')
    return b'\n'.join([rows[0]]+sorted(rows[3:]))+b'\n'

def get():
    expected=Path(__file__).with_name('inputs.json')
    logged={}
    for name,url in URLS.items():
        dst=Path(name)
        if not dst.exists():
            with urlopen(url,timeout=90) as r:
                data=r.read(5_000_000)
            assert len(data)<5_000_000
            raw=normalized(name,data)
            if name=='geometry.csv':
                assert raw.splitlines()[0].decode()==COLUMNS
            with dst.open('xb') as f:
                f.write(raw)
        content=dst.read_bytes()
        logged[name]=dict(url=url,sha256=hashlib.sha256(content).hexdigest(),rows=len(content.splitlines())-1)
        print(name,logged[name]['rows'],logged[name]['sha256'])
    if expected.exists() and json.loads(expected.read_text())!=logged:
        raise SystemExit("Catalog differs from the published input. Check for an archive revision.")
    Path('inputs.json').write_text(json.dumps(logged,indent=2)+'\n')
if __name__=='__main__':
    get()
