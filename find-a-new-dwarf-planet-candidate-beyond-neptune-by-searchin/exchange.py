"""Combine recent Rubin visits with older DECam sources, using their own stations."""
import argparse,time,subprocess,ctypes as ct,json
import numpy as np,pandas as pd
from fink_archive import ROOT as alerts,cones
from survey_api import ROOT
from ztf_tracks import coords
from sky_bridge import southern_fields,metadata
from sky import vec,norm,AS

folder=ROOT/'exchange'


def build():
    folder.mkdir(exist_ok=True,parents=True)
    lib=folder/'exchange.so'
    subprocess.run(['c++','-std=c++17','-shared','-fPIC','-O3','exchange.cpp','-o',lib],check=True)
    mod=ct.CDLL(str(lib.resolve()))
    mod.recent.argtypes=[ct.c_void_p,ct.c_int]
    mod.recent.restype=ct.c_longlong
    mod.combine.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    mod.combine.restype=ct.c_int
    return mod


def fresh(i,limit):
    p=next(alerts.glob(f'cone{i}_*/alerts.csv'))
    d=pd.read_csv(p)
    d=d[d.V<limit].sort_values(['mjd','ra','diaSourceId']).reset_index(drop=True)
    d['id']='R'+d.diaSourceId.astype(str)
    return d


def survey(lib,limit=23.25):
    other=list(southern_fields())
    positions=vec(*np.array([v[1][:2] for v in other]).T)
    rows=[]
    for path in alerts.glob('cone*/alerts.csv'):
        if path.stat().st_size<40:continue
        i=int(path.parent.name.split('_')[0][4:])
        center=cones()[i]
        d=fresh(i,limit)
        if len(d)<2:continue
        x=np.ascontiguousarray(coords(d,center,'X05'))
        n=lib.recent(x.ctypes.data,len(x))
        off=AS*norm(positions-vec(*center))/3600
        if n and min(off)<12:rows.append(dict(tile=i,ra=center[0],dec=center[1],kept=len(d),pairs=n,
                                             nights=d.mjd.astype(int).nunique(),closest=min(off),within=sum(off<7.5)))
    z=pd.DataFrame(rows).sort_values('tile')
    print(z.round(2).to_string(index=False),flush=True)
    print('feasible',len(z),'pairs',sum(z.pairs),'fields',sum(z.within),flush=True)
    z.to_csv(folder/'queue.csv',index=False)
    return z



from functools import lru_cache
from ztf_tracks import keys
from ztf_extra import build as predictor,match,cols
from season_fifth import initial,refine,negative
from sky import observer,tdb
from sky_bridge import detections
from survey_match import prepare
from middle_pair import select


def older(center,maxsep,limit=22.5):
    tabs=[]
    for tag,c,p in southern_fields():
        if AS*norm(vec(*center)-vec(*c[:2]))>maxsep*3600:continue
        x=prepare(pd.read_csv(p),metadata(),wide=True)
        x=select(x)
        x=x[x.V<limit]
        if len(x):tabs.append(x[['id','ra','dec','mjd','V']].assign(tile=tag))
    if not tabs:return None
    y=pd.concat(tabs).drop_duplicates('id').sort_values(['mjd','ra','id']).reset_index(drop=True)
    return y


def combined(r,d,center):
    recent=r[['id','ra','dec','mjd','V']].assign(tile='rubin')
    stacked=pd.concat([recent,d],ignore_index=True)
    a=coords(recent,center,'X05')
    b=coords(d,center,'W84')
    assert np.all(np.diff(a[:,0])>=0) and np.all(np.diff(b[:,0])>=0)
    return stacked,np.ascontiguousarray(np.vstack([a,b]),dtype='f8')


def screen(lib,stack,n,lo,hi,w,gap):
    cnt=np.zeros(5,dtype='i8')
    z=w/'current.tmp'
    status=lib.combine(stack.ctypes.data,len(stack),n,lo,hi,str(z).encode(),cnt.ctypes.data,gap)
    if status:
        z.unlink(missing_ok=True)
        raise RuntimeError(('seed count',status,cnt))
    q=pd.read_csv(z)
    z.unlink()
    return q,cnt


def fit(z,data,center):
    full=[]
    t=data.mjd.values
    u,ix=np.unique(t,return_inverse=True)
    station=np.where(u>60000,'X05','W84')
    assert np.all((station[ix]=='X05')==(data.tile.values=='rubin'))
    o=observer(u,station)[ix]
    st=tdb(u)[ix]
    p=vec(data.ra,data.dec)
    for j in range(0,len(z),1400):
        a=z.iloc[j:j+1400].copy()
        idx=a[keys].values
        y,epoch=initial(a,idx,center,p,o,st)
        best,loss=refine(y,st[idx]-epoch[:,None],o[idx],p[idx])
        a['rms2']=loss
        a['epoch']=epoch
        a['r']=norm(best[:,:3])
        a[cols]=best
        a=a[(a.rms2<.35)&(a.r>52)]
        if len(a):
            a['ids']=[' '.join(group) for group in data.id.to_numpy()[a[keys].values]]
            full.append(a)
    return pd.concat(full,ignore_index=True) if full else z.iloc[:0]


def run(index,lib,maxsep=7.5,limit=23.25,cap=12000):
    t=time.monotonic()
    center=cones()[index]
    w=folder/f'{index:03d}'
    if (w/'stats.json').exists():return
    w.mkdir(exist_ok=True,parents=True)
    r=fresh(index,limit)
    d=older(center,maxsep)
    if d is None:return
    tab,stack=combined(r,d,center)
    count=lib.recent(stack.ctypes.data,len(r))
    print('start',index,len(r),len(d),count,'load',round(time.monotonic()-t,2),flush=True)
    if count>cap or len(d)>185000:return
    z,cnt=screen(lib,stack,len(r),0,count,w,175.)
    print('screen',index,cnt.tolist(),round(time.monotonic()-t,2),flush=True)
    a=fit(z,tab,center) if len(z) else z
    if len(a):
        a.to_csv(w/'fits.csv.gz',index=False)
        tab.to_csv(w/'data.csv.gz',index=False)
    stats=dict(tile=int(index),fresh=len(r),old=len(d),counts=cnt.tolist(),fits=len(a),maxsep=maxsep,limit=limit)
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stats,default=lambda x:x.item()))
    tmp.replace(w/'stats.json')
    print('done',index,len(a),'seconds',round(time.monotonic()-t,2),flush=True)


def main():
    lib=build()
    z=survey(lib)
    for r in z[(z.within>0)&(z.pairs<=12000)].sort_values('pairs').itertuples():
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        try:run(r.tile,lib)
        except RuntimeError as e:print('fail',r.tile,str(e)[:170],flush=True)


if __name__=='__main__':main()
