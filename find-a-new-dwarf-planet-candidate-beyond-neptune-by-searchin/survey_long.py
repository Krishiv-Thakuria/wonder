"""Search the isolated tracklet file for independent support of NSC arcs."""
import json,time,argparse
from types import SimpleNamespace
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from survey_api import ROOT
from survey_bound import profile
from b1_link import solution,support
from anchors import Arc
from sky import tdb,observer,dtype,vec,norm,rows,SYSTEM,AS,stations,elements
from season_fifth import predict,negative
from orbit import Fit

folder=ROOT/'long'


@lru_cache(maxsize=2)
def sources(file):
    return pd.read_csv(file)


def jobs(start=0,stop=56):
    for tile in range(start,stop):
        src=ROOT/'wide'/f'{tile:04d}.sources.csv.bz2'
        b=ROOT/'wide-bound'/f'{tile:04d}.csv'
        f=ROOT/'wide-fits'/f'{tile:04d}.csv'
        if not (b.exists() and f.exists() and min(b.stat().st_size,f.stat().st_size)>12):continue
        bound=pd.read_csv(b)
        fit=pd.read_csv(f)
        use=bound.merge(fit[['seed','span','catalog_max']],on='seed')
        use=use[(use.catalog_max>1.)&(use.rms<.225)&(use.H<7.1)&(use.span>10.)]
        seeds=pd.read_csv(ROOT/'wide'/f'{tile:04d}.csv.gz')
        for r in use.sort_values('rms').itertuples():
            key=f'wide-{tile:04d}-{r.seed}'
            if (folder/(key+'.json')).exists():continue
            ix=seeds.iloc[r.seed][['i','j','k','l']].values.astype(int)
            yield key,sources(src).iloc[ix].copy()
    if start>0:return
    for region in ['dense','dense28']:
        for band in ['gri','z']:
            file=ROOT/region/(band+'-result.csv')
            if not file.exists() or file.stat().st_size<50:continue
            x=pd.read_csv(file)
            x=x[(x.rms<.080)&(x.span>15)&(x.H<5.85)]
            for r in x.sort_values('rms').head(50).itertuples():
                key=f'{region}-{band}-{r.seed}'
                if (folder/(key+'.json')).exists():continue
                d=sources(ROOT/region/(band+'-sources.csv.gz'))
                yield key,d[d.id.isin(r.ids.split())].copy()


def family(d):
    p=profile(d)
    raw=np.zeros(len(d),dtype=dtype)
    for col in ['mjd','ra','dec','mag']:raw[col]=d[col]
    raw['code']=b'W84'
    a=Arc(raw)
    z=np.linspace(max(27.,p['lo']*.992),p['hi']*1.008,201)
    rate=np.linspace(-1.,1.,91)[:,None]*np.sqrt(2*SYSTEM/z)
    st,cost,rms=a.profile(z,rate)
    s=st[negative(st)&(rms<np.hypot(p['rms'],.21))]
    if len(s)>1400:s=s[np.linspace(0,len(s)-1,1400).astype(int)]
    return a,np.vstack([s,p['state']]),p


def select(raw,d,a,s):
    # Ample coarse sky box. A daily query uses a common geocenter and
    # the same trial orbits for every observatory, followed by exact times.
    dt=np.abs(raw['mjd']-a.epoch)
    ok=(dt>150)&(dt<3800)&(abs(raw['dec']-d.dec.mean())<16)&(
        abs((raw['ra']-d.ra.iloc[0]+180)%360-180)<36)
    w=raw[ok]
    v=vec(w['ra'],w['dec'])
    t=w['mjd']
    month=(t/28).astype(int)
    days=t.astype(int)
    positions=[]
    # Reject by approximate month boxes before the higher resolution orbit grid.
    ix=np.argsort(month)
    parts=np.split(ix,np.flatnonzero(np.diff(month[ix]))+1)
    for part in parts:
        if not len(part):continue
        when=np.array([month[part[0]]*28+14.])
        u=predict(s[::max(1,len(s)//70)],tdb(when)-a.epoch,observer(when,'500'))[0][:,0]
        use=part[np.all((v[part]>=u.min(0)-.025)&(v[part]<=u.max(0)+.025),axis=1)]
        for day in np.unique(days[use]):
            j=use[days[use]==day]
            stamp=np.array([day+.5])
            center=predict(s[:1],tdb(stamp)-a.epoch,observer(stamp,'500'))[0][0,0]
            spread=norm(u-u[-1]).max()*2+.015
            j=j[norm(v[j]-center)<spread]
            if not len(j):continue
            sky=predict(s,tdb(stamp)-a.epoch,observer(stamp,'500'))[0][:,0]
            delta,which=cKDTree(sky).query(v[j])
            hit=delta*AS<110+85*abs(day-a.epoch)/365.25
            for k,m in zip(j[hit],which[hit]):positions.append((k,m))
    if not positions:return pd.DataFrame()
    ids,grid=np.array(positions).T
    w=w[ids]
    p=pd.DataFrame(dict(ra=w['ra'],dec=w['dec'],mjd=w['mjd'],station=np.char.decode(w['code']),
                    id=np.char.strip(np.char.decode(w['name'])),V=w['mag'],line=w['line'],grid=grid))
    return p[p.station.isin({a.decode() for a in stations()})].reset_index(drop=True)


def whole(raw,d,a,seed,other):
    subset=[]
    for r in (seed,other):
        same=raw[(abs(raw['mjd']-r.mjd)<.48)&(raw['code']==r.station.encode())]
        indices=same[np.char.strip(same['name'])==r.id.encode()]
        subset.extend(indices)
    q=np.unique(np.array(subset,dtype=dtype))
    if len(q)<2 or not len(seed.id) or not len(other.id):return
    x=pd.concat([d[['mjd','ra','dec']].assign(station='W84'),
        pd.DataFrame(dict(mjd=q['mjd'],ra=q['ra'],dec=q['dec'],station=np.char.decode(q['code'])))])
    s=seed[['x','y','z','vx','vy','vz']].to_numpy(dtype=float)
    fit=Fit(x.mjd.values,x.station.values,x.ra.values,x.dec.values,.2,epoch=a.epoch).solve(s)
    el=elements(fit.state)
    if fit.rms>.35 or el['a']<=0 or el['q']<12:return
    return dict(first=seed.id,second=other.id,n=len(x),rms=fit.rms,maximum=max(norm(fit.res)),
           state=fit.state.tolist(),epoch=a.epoch,**el)


def process(key,d,raw):
    start=time.time()
    a,s,p=family(d)
    w=select(raw,d,a,s)
    rec=dict(key=key,ids=d.id.tolist(),H=p['H'],r=p['r'],rms=p['rms'],states=len(s),corridor=len(w),
             fitted=0,candidates=0,truncated=False,solutions=[])
    if len(w):
        seed=w[w.V.isna()|(abs(w.V-d.V.median())<1.8)].reset_index(drop=True).copy()
        if len(seed):
            st,err=solution(a,s,seed)
            cols=['x','y','z','vx','vy','vz']
            seed[cols]=st
            seed['error']=err
            seed=seed[err<.25].sort_values('error').reset_index(drop=True)
            rec['fitted']=len(seed)
            if len(seed)*len(w)>30000000:
                seed=seed.head(max(1,30000000//len(w)))
                rec['truncated']=True
            seen=set()
            for i,j,ds in support(seed,a,seed[cols].values,w):
                u,v=seed.iloc[i],w.iloc[j]
                pair=tuple(sorted([(u.id,u.station,int(u.mjd)),(v.id,v.station,int(v.mjd))]))
                if pair in seen:continue
                seen.add(pair)
                if len(seen)>40:
                    rec['truncated']=True
                    break
                result=whole(raw,d,a,u,v)
                if result:
                    rec['solutions'].append(result)
                    print('link',key,u.id,v.id,result['rms'],result['r'],flush=True)
            rec['candidates']=len(seen)
    print(key,'R',round(p['r'],2),'H',round(p['H'],2),'mesh',len(s),'rows',len(w),
          'fits',rec['fitted'],'groups',rec['candidates'],'ok',len(rec['solutions']),
          'seconds',round(time.time()-start,2),flush=True)
    (folder/(key+'.json')).write_text(json.dumps(rec,indent=2))


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--stop',type=int,default=56)
    opt=cli.parse_args()
    folder.mkdir(exist_ok=True)
    end=time.time()+opt.minutes*60.
    raw=rows()
    w=raw[(raw['mjd']>52000)&(raw['mjd']<61500)]
    failed=set()
    while True:
        for key,d in jobs(opt.start,opt.stop):
            if key in failed:continue
            if (ROOT/'halt').exists() or (opt.minutes and time.time()>end):break
            try:process(key,d,w)
            except Exception as e:
                import traceback
                print('skipped',key,repr(e)[:150],flush=True)
                traceback.print_exc()
                failed.add(key)
        if (ROOT/'halt').exists() or time.time()>end:break
        time.sleep(120)
