"""Rebuild Q5 selection metadata from public GETs, or verify a local cache."""
from pathlib import Path
import hashlib, json, sys, urllib.request, xml.etree.ElementTree as ET
root = Path(__file__).resolve().parent
pins = json.loads((root/'retrieval.json').read_text())
assert __debug__
for name, item in pins.items():
    path = root/name
    if not path.exists():
        if sys.argv[1:] != ['--online']:
            raise SystemExit('Missing metadata '+name+' (use --online to retrieve)')
        with urllib.request.urlopen(item['url'],timeout=90) as response:
            raw=response.read(2000000)
    else:
        raw=path.read_bytes()
    if name.endswith('.xml'):
        values=[e.text for e in ET.fromstring(raw).findall('{*}CommonPrefixes/{*}Prefix')]
    elif name.endswith('.tsv'):
        values=[s for s in raw.decode().splitlines() if s.strip() and not s.startswith('#')]
    else:
        values=raw.decode().splitlines()
    if hashlib.sha256(('\n'.join(values)+'\n').encode()).hexdigest()!=item['content']:
        raise SystemExit('Selection input changed: '+name)
    if hashlib.sha256(raw).hexdigest()!=item['raw']:
        print('Raw bytes differ, exact parsed content matches',name)
    if not path.exists():
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(raw)
print('Verified selection metadata')
