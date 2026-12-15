"""Blind linkage of two distinct observing windows at SkyMapper Q55."""
import argparse,time,json,ctypes as ct,subprocess
from pathlib import Path
import numpy as np,pandas as pd
from skyfit import prepare,fields,get,filtered,file,root,DATA,site
from ztf_sparse import fitall,seasons
from ztf_tracks import coords,keys
from ztf_extra import match,build as predictor,cols
from sky import vec,norm,AS,elements
from orbit import Fit

folder=root/'pairs'


def build(where=folder):
    where.mkdir(exist_ok=True,parents=True)
    src=Path('survey_seasons.cpp').read_text()
    # Retain the older survey implementation and widen the interval
    # for these brighter northern and southern alert samples.
    for a,b,n in [('1./49.','1./28.',1),('1./54.','1./31.',1),
                  ('1./50.','1./29.',2),('dt*87+1','dt*160+1',1),
                  ('if(dt<2.','if(dt<.82',1)]:
        assert src.count(a)==n
        src=src.replace(a,b)
    lib=where/'pairs.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',lib],
                  check=True,input=src,text=True)
    f=ct.CDLL(str(lib.resolve())).seasons
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f


def trial(fn,x,center,path,station=site,span=1450.):
    p=np.ascontiguousarray(coords(x,center,station=station),dtype='f8')
    assert np.all(np.diff(p[:,0])>=0)
    n=np.zeros(6,dtype='i8')
    status=fn(p.ctypes.data,len(p),str(path).encode(),n.ctypes.data,span)
    if status:
        path.unlink(missing_ok=True)
        raise RuntimeError((status,n))
    q=pd.read_csv(path)
    path.unlink()
    if len(q):
        t=x.mjd.to_numpy()[q[keys].values]
        year=seasons(t,center[0])
        keep=(year[:,0]==year[:,1])&(year[:,2]==year[:,3])&(year[:,1]<year[:,2])
        q=q[keep].reset_index(drop=True)
    a=fitall(x,q,center,station=station,minimum=30.5)
    return a,n,len(q)


def fullfit(d,seed,station=site):
    def fit(x,st):
        return Fit(x.mjd.values,station,x.ra.values,x.dec.values,.2,epoch=seed.epoch,
                   limits=(d.mjd.min()-1,d.mjd.max()+1)).solve(st)
    f=fit(d,seed[cols].to_numpy(dtype=float))
    e=elements(f.state)
    v=dict(ids=' '.join(sorted(d.id)),n=len(d),span=np.ptp(d.mjd),
           rms=f.rms,H=np.median(d.V-5*np.log10(e['r']*norm(f.state[:3]-f.obs))),
           spread=np.ptp(d.V),**e)
    if e['q']>8 and e['a']>0 and f.rms<.35 and len(d)>4:
        err=[]
        for r in d.itertuples():
            tr=d[abs(d.mjd-r.mjd)>.55]
            if len(tr)<4:continue
            g=fit(tr,f.state)
            pos=g.predict(np.array([r.mjd]),station)[0]
            err.append(norm(vec(*pos[0])-vec(r.ra,r.dec))*AS)
        if err:v['hold']=max(err)
    return v


def scan(i,d,center,fn,fp,w,station=site,selection=None):
    start=time.monotonic()
    if selection is None:selection=(d.nimaflags==0)&(d['flags']==0)&(d.class_star>.17)&d.mean_fwhm.between(1.45,11.)
    x=d[selection]
    print('start',i,len(d),len(x),flush=True)
    if not 4<=len(x)<=16000:raise ValueError('seed limit')
    w.mkdir(exist_ok=True,parents=True)
    a,n,pairs=trial(fn,x,center[:2],w/'pairs.part',station=station)
    print('seeds',i,n.tolist(),pairs,len(a),flush=True)
    stats=dict(tile=i,raw=len(d),kept=len(x),counts=n.tolist(),pairs=pairs,refined=len(a),tests=0,hits=[0]*9,
               unique=0,passed=0)
    if len(a):
        a[keys]=x.index.to_numpy()[a[keys].values]
        a['ids']=[' '.join(g) for g in d.id.to_numpy()[a[keys].values]]
        a.to_csv(w/'orbits.csv.gz',index=False)
        h,c=match(fp,d,a,center,w,window=2100.,station=station)
        stats['tests']=int(c[1])
        if len(h):
            j=h.trial.values
            mag=d.V.values[a[keys].values[j]]
            y=h[(h.sep<2.5)&(abs(d.V.values[h.member]-np.median(mag,axis=1))<1.35)]
            stats['hits']=y.groupby('control').size().reindex(range(9),fill_value=0).to_list()
            y.to_csv(w/'offsets.csv',index=False)
            records=[]
            seen=set()
            for m in y[y.control==0].itertuples():
                r=a.iloc[m.trial]
                idx=tuple(sorted(r[keys].values.astype(int).tolist()+[m.member]))
                if idx in seen:continue
                seen.add(idx)
                visits=d.iloc[list(idx)]
                try:v=fullfit(visits,r,station)
                except (ValueError,OverflowError,np.linalg.LinAlgError):continue
                records.append(dict(trial=m.trial,extra=m.id,nseason=len(set(seasons(visits.mjd,center[0]))),**v))
            if records:
                z=pd.DataFrame(records)
                z.to_csv(w/'fits.csv',index=False)
                stats['unique']=len(z)
                stats['passed']=int(sum(z.hold<1.2)) if 'hold' in z else 0
                d[d.id.isin(' '.join(z.ids).split())].to_csv(w/'positions.csv',index=False)
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stats))
    tmp.replace(w/'stats.json')
    print('done',i,stats['tests'],stats['hits'],stats['unique'],stats['passed'],round(time.monotonic()-start,1),flush=True)


def run(minutes):
    table=fields()
    fn=build()
    fp=predictor(folder)
    end=time.monotonic()+minutes*60
    failed=set()
    while True:
        for r in table.itertuples():
            if (folder/'stop').exists() or (root/'stop').exists() or (DATA/'epoch/halt').exists():return
            w=folder/f'{r.tile:03d}'
            if not file(filtered(r)).exists() or (w/'stats.json').exists() or r.tile in failed:continue
            d=prepare(get(filtered(r),200000))
            try:scan(r.tile,d,(r.ra,r.dec,r.radius),fn,fp,w)
            except (ValueError,RuntimeError) as ex:
                print('fail',r.tile,str(ex)[:130],flush=True)
                failed.add(r.tile)
        if time.monotonic()>end:return
        time.sleep(55)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    run(p.parse_args().minutes)
