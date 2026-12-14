"""Sequential bounded ALeRCE TAP fields along the northern ecliptic."""
import argparse,time,requests
from functools import lru_cache
import numpy as np,pandas as pd
from sky import AS,vec,norm
from ztf_tracks import root,build,run
from ztf_sample import objects,get,path

dest=root/'survey'
controls=[(26.4,-1.25,1.5),(59.,8.25,1.5),(337.,-11.15,1.5),(197.,23.,1.5),
          (155.,-11.,1.5),(128.5,26.9,1.5)]


@lru_cache(None)
def fields():
    # Aim first at the northern crossing of the Galactic plane, then
    # adjacent rows. Keep all coordinates independent of alert outcomes.
    rows=list(controls)
    for h in [0,4,-4,9,-9,15,-15]:
        for j in range(18):
            k=(j//2+1)*(1 if j%2==0 else -1)
            ra=90.+3.25*k+(.9 if h else 0.)
            dec=round(np.rad2deg(np.arctan(np.sin(np.deg2rad(ra))*np.tan(np.deg2rad(23.439))))+h,4)
            if min(AS*norm(vec(ra,dec)-vec(*np.array(rows).T[:2])))<2.98*3600:continue
            rows.append((ra,dec,1.5))
    return rows


def search(start,stop,delay,maxmb,span):
    dest.mkdir(exist_ok=True,parents=True)
    f=build(dest)
    failures=0
    last=0.
    for i,(ra,dec,r) in enumerate(fields()):
        if not start<=i<stop:continue
        sql=objects(ra,dec,r)
        marker=root/(path(sql).name[:16]+'-'+str(span))/'run.json'
        if marker.exists():continue
        if (root/'stop').exists():break
        if sum(p.stat().st_size for p in root.rglob('*') if p.is_file())>maxmb*1e6:
            print('pause at storage target',flush=True)
            break
        try:
            if not path(sql).exists():time.sleep(max(0,last+delay-time.monotonic()))
            if (root/'stop').exists():break
            print('field',i,ra,dec,r,flush=True)
            q=get(sql)
            last=time.monotonic()
            if len(q)>92000:
                print('dense',i,len(q),flush=True)
                continue
            run(ra,dec,r,span,True,f)
            failures=0
        except (ValueError,RuntimeError,requests.RequestException) as e:
            print('failed',i,str(e)[:170],flush=True)
            if isinstance(e,requests.HTTPError) and e.response.status_code in [401,403,429]:break
            failures+=1
            last=time.monotonic()+40*failures
            if failures>=3:break


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--stop',type=int,default=12)
    cli.add_argument('--maxmb',type=float,default=560)
    cli.add_argument('--delay',type=float,default=32)
    cli.add_argument('--span',type=int,default=75)
    a=cli.parse_args()
    search(a.start,a.stop,max(25,a.delay),a.maxmb,a.span)
