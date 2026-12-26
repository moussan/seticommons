"""Retrieve first twelve 2018 pilot light curves, never any other season."""
import time
from concurrent.futures import ThreadPoolExecutor
from sample import select, root, fetch
def load(row):
    n,*_,field=row
    for site in 'ACS':
        f='data/KB18'+n+'/pysis/KMT'+site+field+'_I.pysis'
        try:
            a=fetch(n+site+'.pysis',root+f)
            print(n,site,len(a),flush=True)
        except OSError as e:
            print(n,site,'unavailable',type(e).__name__,flush=True)
        time.sleep(.75)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(load,select()[:12]))
