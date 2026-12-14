"""Independent blind NSC sample in the crowded southern Galactic plane."""
import argparse, time
import requests
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from sky import vec,AS,norm
from survey_fields import exposures
from survey_api import ROOT,object_query,nsc,write

base=ROOT/'galactic'


def rank():
    d=exposures()
    d=d[(abs(d.glat)<9)&(abs(d.elat)<20)&(d.depth95>20.5)&(d.fwhm<1.95)].sort_values('mjd')
    grid=np.unique(np.round(d[['ra','dec']].values*2)/2,axis=0)
    sky=vec(d.ra,d.dec)
    centers=vec(*grid.T)
    tree=cKDTree(sky)
    options=[]
    for i,ids in enumerate(tree.query_ball_point(centers,.89*3600/AS)):
        if len(ids)<12:continue
        e=d.iloc[ids]
        # Bin one southern winter per year, splitting at MJD 51544 + k years.
        day=np.unique(e.mjd.astype(int))
        seasons,counts=np.unique(np.floor((day-51544)/365.25).astype(int),return_counts=True)
        if len(day)<9 or len(seasons)<3:continue
        g=e.glat.median()
        b=e.elat.median()
        if abs(g)>7 or abs(b)>15:continue
        depth=e.depth95.median()
        score=np.sum(np.minimum(counts,6)**.7)*np.clip(depth-19,1.5,4)/(1+abs(b)/10)
        options.append((score,i,len(day),len(seasons),len(ids),g,b,depth))
    picked=[]
    fields=[]
    for score,i,days,years,n,g,b,depth in sorted(options,reverse=True):
        if picked and min(norm(centers[i]-np.array(picked)))*AS<1.48*3600:continue
        picked.append(centers[i])
        fields.append(dict(tile=len(fields),ra=grid[i,0],dec=grid[i,1],radius=.74,
            nights=days,years=years,visits=n,glat=g,elat=b,depth=depth,score=score))
    return pd.DataFrame(fields)


def fields():
    base.mkdir(exist_ok=True,parents=True)
    p=base/'fields.csv'
    if not p.exists():rank().to_csv(p,index=False)
    return pd.read_csv(p)


def fetch(w,cap):
    failures=0
    for r in w.itertuples():
        if (ROOT/'halt').exists():break
        target=base/f'{r.tile:03d}.csv.gz'
        if target.exists():continue
        if sum(x.stat().st_size for x in base.glob('*.csv.gz'))>=cap*1000000:break
        # Use one anonymous sequential request per field. Keep the same
        # NSC requirements as the original survey but cut at 23.5 in crowded sky.
        sql=object_query(r.ra,r.dec,r.radius).replace('24.3','23.5')
        t=time.monotonic()
        try:
            data=nsc(sql,timeout=325)
            if not data.startswith(b'id,ra,dec,mjd') or not data.endswith(b'\n'):
                raise ValueError('bad table')
            n=data.count(b'\n')-1
            if b'ERROR' in data or n in (100000,250000,500000,1000000):
                raise ValueError('possible truncation')
            write(target,data)
            print('field',r.tile,r.ra,r.dec,'rows',n,'size',target.stat().st_size,
                  'seconds',round(time.monotonic()-t,1),flush=True)
            failures=0
        except Exception as exc:
            failures+=1
            print('failure',r.tile,repr(exc)[:110],flush=True)
            if failures==3 or (isinstance(exc,requests.HTTPError) and exc.response.status_code in [401,403,429]):break
            time.sleep(30*failures)
        time.sleep(15)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=0)
    p.add_argument('--cap',type=int,default=450,help='soft limit in decimal MB')
    a=p.parse_args()
    w=fields()
    print(len(w),'fields')
    print(w.head(8).round(2).to_string(index=False))
    fetch(w[(w.tile>=a.start)&(w.tile<a.stop)],a.cap)
