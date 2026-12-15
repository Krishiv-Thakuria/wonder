"""Search the predicted patch on other nights for a bound short-arc orbit."""
from pathlib import Path
import numpy as np,pandas as pd
import time,argparse
from dad_tracks import sample,base
from dad_profile import Arc,dtype
from sky import AS,vec,norm,unit,lonlat,tdb,observer,SYSTEM
from season_fifth import predict,negative
from survey_repeat import fetch,exposures
from survey_api import ROOT
from scipy.spatial import cKDTree

targets=['G5sJ2Bj','FUJ51Xp','G5sE1mu','FUlI1N8','G5sC1ka','G1t61NT','NQdBk','NQwq5','NQwp2']


def grid(d,n=900,radial=25):
    x=np.zeros(len(d),dtype=dtype)
    x['code']=b'W84'
    for k in ['ra','dec','mjd']:x[k]=d[k]
    arc=Arc(x)
    depth=np.geomspace(29.,165.,n)
    speed=np.linspace(-1.,1.,radial)[:,None]*np.sqrt(2*SYSTEM/depth)
    b,c,r=arc.profile(depth,speed)
    ok=negative(b)&(r<.32)
    return arc,b[ok]


def options(d,a,b,exp):
    e=exp[AS*norm(vec(exp.ra,exp.dec)-vec(d.ra.mean(),d.dec.mean()))<3.5*3600].copy()
    e['mid']=e.mjd+e.exptime/172800.
    gap=abs(e.mid-a.epoch)
    e=e[(gap>1.1)&(gap<100)&(e.depth95>d.mag.median()-.8)].sort_values('mid')
    items=[]
    for day,u in e.groupby(e.mid.astype(int)):
        paths=[]
        for r in u.itertuples():
            pos=predict(b,tdb(np.array([r.mid]))-a.epoch,observer(np.array([r.mid]),'W84'))[0][:,0]
            if min(norm(pos-vec(r.ra,r.dec)))*AS<1.08*3600:paths.append(pos)
        if not paths:continue
        p=np.concatenate(paths)
        c=unit(p.mean(0))
        ra,dec=lonlat(c)
        radius=max(15.,max(AS*norm(p-c))+8.)
        items.append(dict(day=day,ra=ra,dec=dec,radius=radius,visits=len(u),usable=len(paths),
            depth=u.depth95.median(),first=u.mjd.min(),last=u.mjd.max(),gap=abs(day-a.epoch)))
    return pd.DataFrame(items)


def execute(name,d,a,b,e,r,w):
    exp=e[e.mjd.astype(int)==r.day]
    raw=fetch(r.ra,r.dec,r.radius/3600,r.first-.0001,r.last+.0001)
    h=[]
    for v in exp.itertuples():
        x=raw[abs(raw.mjd-v.mjd)<.000007].copy()
        if not len(x):continue
        x['start']=x.mjd
        x['mjd']=v.mjd+v.exptime/172800.
        x['expnum']=v.expnum
        pos=predict(b,tdb(np.array([x.mjd.iloc[0]]))-a.epoch,observer(np.array([x.mjd.iloc[0]]),'W84'))[0][:,0]
        delta,ix=cKDTree(pos).query(vec(x.ra,x.dec))
        x['dist']=delta*AS
        x['idx']=ix
        h.append(x[x.dist<6.].copy())
    tab=pd.concat(h,ignore_index=True) if h else pd.DataFrame(columns=['mjd','dist','mag_auto'])
    tab.to_csv(w/f'day-{r.day}.csv',index=False)
    print('epoch',name,r.day,'raw',len(raw),'close',len(tab),'within 1',sum(tab.dist<1.),
          'similar',sum((abs(tab.mag_auto-d.mag.median())<1.25)&(tab.dist<1.5)),flush=True)


def run(first,stop,limit):
    raw=sample()
    e=exposures()
    for name in targets[first:stop]:
        d=raw[raw.movid==name].copy()
        assert d.key.nunique()==1
        a,b=grid(d)
        w=base/'patch'/name
        w.mkdir(exist_ok=True,parents=True)
        if not len(b):continue
        candidates=options(d,a,b,e)
        print('search',name,'positions',len(d),'states',len(b),'dates',len(candidates),flush=True)
        candidates.to_csv(w/'options.csv',index=False)
        if not len(candidates):continue
        print(candidates[['day','radius','usable','depth','gap']].round(2).to_string(index=False),flush=True)
        o=candidates[(candidates.radius<400)&(candidates.gap>2)].sort_values(['usable','radius'],ascending=[False,True])
        for r in o.head(limit).itertuples():
            if (ROOT/'halt').exists() or (base/'stop').exists():return
            if (w/f'day-{r.day}.csv').exists():continue
            try:execute(name,d,a,b,e,r,w)
            except Exception as err:
                print('unavailable',name,r.day,type(err).__name__,str(err)[:98],flush=True)
                if getattr(getattr(err,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(30)
            time.sleep(10)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=len(targets))
    p.add_argument('--limit',type=int,default=0)
    c=p.parse_args()
    run(c.start,c.stop,c.limit)
