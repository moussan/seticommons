"""One cached computation per star. Results keyed by input and executable content."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,subprocess,os
exe=Path('search').resolve()
version=hashlib.sha256(exe.read_bytes()).digest()
def series():
    with open('series.dat','rb') as f:
        for header in f:
            yield header+b''.join(next(f) for i in range(int(header.split()[-1])))
def compute(data):
    d=Path('work',data.split(maxsplit=1)[0].decode());d.mkdir(parents=True,exist_ok=True)
    tag=hashlib.sha256(version+data).hexdigest()
    marker=d/'done'
    if not marker.exists() or marker.read_text()!=tag:
        marker.unlink(missing_ok=True)
        (d/'series.dat').write_bytes(data)
        subprocess.run([exe],cwd=d,check=True)
        marker.write_text(tag)
    return d
with ThreadPoolExecutor(int(os.environ.get('JOBS',3))) as pool:
    dirs=list(pool.map(compute,series()))
for name in ['observed','triggers','pairs','draws','held','duration','long_only']:
    with open(name+'.csv','wb') as out:
        for j,d in enumerate(dirs):
            with open(d/(name+'.csv'),'rb') as src:
                header=next(src)
                if not j:out.write(header)
                out.write(src.read())
