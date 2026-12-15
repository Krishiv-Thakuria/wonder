"""Measure changes in a third MPC snapshot without altering the older searches."""
from daily_change import *
from fetch import sources
import daily_change,requests
root=ROOT/'third'
def download(name):
    dest=root/name
    if dest.exists():return
    if (ROOT/'halt').exists() or (root/'stop').exists():raise RuntimeError('paused')
    temp=dest.with_suffix('.tmp')
    with requests.get(sources[name],stream=True,timeout=(30,330)) as res:
        res.raise_for_status()
        size=int(res.headers['Content-Length'])
        if size>170e6:raise ValueError(size)
        print('fetching',name,res.headers.get('Last-Modified'),size,flush=True)
        with temp.open('wb') as f:
            for chunk in res.iter_content(262144):
                f.write(chunk)
                if f.tell()>size or (ROOT/'halt').exists():raise RuntimeError('limit')
    if temp.stat().st_size!=size:raise ValueError('truncated')
    temp.replace(dest)
def run():
    root.mkdir(exist_ok=True)
    daily_change.folder=root
    for n in ['Distant.txt','itf.txt.gz']:download(n)
    changed(root/'itf.txt.gz')
    for k in ('added','removed'):profile(k)
if __name__=='__main__':run()
