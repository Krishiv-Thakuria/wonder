"""Three-season PTF search independent of the target coordinates."""
from ptf_sky import *
from ztf_sparse import build,trial,fitall,seasons
from ztf_tracks import keys
from orbit import Fit
from known import Catalog
from sky import elements
import json
cols=['x','y','z','vx','vy','vz']

def screen(tile,link,gap=15.,limit=2100.,cap=22000):
    path=sky/f'{tile:03d}.csv.gz'
    a=pd.read_csv(path)
    center=list(centers())[tile][:2]
    y=seasons(a.mjd.values,center[0])
    n=len(np.unique(y))
    print('cone',tile,len(a),'seasons',n,np.unique(y,return_counts=True)[1],flush=True)
    if n<3:return
    if len(a)>cap:a=a.nsmallest(cap,'V').sort_values(['mjd','sid']).reset_index(drop=True)
    w=sky/f'{tile:03d}'
    w.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    q,c=trial(link,a,center,w/'trial.part',gap,limit,.8)
    b=fitall(a,q,center,minimum=50.)
    info=dict(tile=tile,n=len(a),cap=cap,limit=limit,gap=gap,seasons=n,counters=c.tolist(),tested=len(q),kept=len(b))
    print('selection',info,'seconds',round(time.monotonic()-start,2),flush=True)
    if len(b):
        b['ids']=[' '.join(s) for s in a.id.to_numpy(dtype=object)[b[keys].values]]
        b.to_csv(w/'pairs.csv.gz',index=False)
    (w/'counts.json').write_text(json.dumps(info))
    return a,b

def run(start,stop,minutes):
    end=time.monotonic()+minutes*60
    link=build(sky)
    while True:
        for i in range(start,stop):
            if (ROOT/'halt').exists() or (folder/'stop').exists() or (sky/'stop').exists():return
            if not (sky/f'{i:03d}.csv.gz').exists() or (sky/f'{i:03d}'/'counts.json').exists() or (sky/f'empty-{i}').exists():continue
            try:
                x=screen(i,link)
                if x is None:(sky/f'empty-{i}').touch()
            except Exception as e:print('problem',i,type(e).__name__,str(e)[:128],flush=True)
        if time.monotonic()>=end:return
        time.sleep(44)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=28)
    a=p.parse_args()
    run(a.start,a.stop,a.minutes)
