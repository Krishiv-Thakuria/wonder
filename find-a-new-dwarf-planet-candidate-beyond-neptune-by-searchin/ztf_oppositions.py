"""Search four different apparitions in the same-night ZTF group archive."""
from ztf_nightly import positions,grid,query,path,get,dest,root
from ztf_tracks import coords,site
from four_years import build,fitall,seasons,keys,ct,pd,np,json,subprocess,time,argparse,predict,match,inspect,Catalog
from survey_api import ROOT
from pathlib import Path
home=root/'oppositions'
def data(i):
    raw=get(query(*grid()[i]))
    a=positions(raw)
    a['year']=seasons(a.mjd,grid()[i][0])
    return a
def reduced(i,d):
    identified={}
    p=dest/f'{i:03d}'/'tests.json'
    for row in json.loads(p.read_text()):
        if row.get('catmax',999)>1.5:continue
        for key in row['ids'].split():identified[key]=row['nearest']
    which=d.id.map(identified)
    mask=which.isna()|~pd.DataFrame(dict(name=which,year=d.year)).duplicated()
    return d[mask].reset_index(drop=True)
def scan(f,d,center,w,lower):
    p=np.ascontiguousarray(coords(d,center),dtype='f8')
    yr=np.ascontiguousarray(d.year,dtype='i4')
    assert np.all(np.diff(yr)>=0) and np.all(np.diff(p[:,0])>=0)
    n=np.zeros(6,dtype='i8')
    file=w/'proposals.part'
    try:
        code=f(p.ctypes.data,yr.ctypes.data,len(p),str(file).encode(),n.ctypes.data,lower,1200.,3200.)
        if code:raise RuntimeError((code,n))
        q=pd.read_csv(file)
    finally:file.unlink(missing_ok=True)
    a=fitall(d,q,center,station=site,minimum=lower-1) if len(q) else q
    return n,a
def test(i,w,lib,lower,cat):
    allrows=data(i)
    d=reduced(i,allrows)
    field=grid()[i]
    start=time.monotonic()
    n,z=scan(lib[0],d,field[:2],w,lower)
    s=dict(tile=i,allrows=len(allrows),rows=len(d),counts=n.tolist(),fitted=len(z),hits=[0]*9,predicted=0,solutions=0)
    if len(z):
        z['ids']=[' '.join(a) for a in d.id.to_numpy()[z[keys].values]]
        z.to_csv(w/'seeds.csv.gz',index=False)
        d.iloc[np.unique(z[keys].values)].to_csv(w/'seed-points.csv',index_label='idx')
        h,c=match(lib[1],allrows,z,field,w,window=3320.,station=site,seeds=d)
        s['predicted']=int(c[1])
        if len(h):
            h=h[h.sep<1.5].copy()
            s['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            h.to_csv(w/'matches.csv',index=False)
            if s['hits'][0]:
                a=inspect(z,allrows,h,cat,site=site)
                s['solutions']=len(a)
                if len(a):
                    a.to_csv(w/'orbits.csv',index=False)
                    allrows[allrows.id.isin(' '.join(a.ids).split())].to_csv(w/'positions.csv',index=False)
    print('done',i,len(d),n.tolist(),len(z),s['hits'],s['solutions'],round(time.monotonic()-start,2),flush=True)
    (w/'stats.json').write_text(json.dumps(s,default=int))
def run(begin,stop,lower,cap,wait):
    sub=home/f'r{lower}'
    lib=(build(sub),predict(sub))
    cat=Catalog()
    end=time.monotonic()+wait*60
    while True:
        for i in range(begin,min(stop,len(grid()))):
            if (root/'stop').exists() or (ROOT/'halt').exists() or (home/'stop').exists():return
            w=sub/f'{i:03d}'
            p=dest/f'{i:03d}'/'stats.json'
            if (w/'stats.json').exists() or (w/'issue-v2.txt').exists() or not p.exists():continue
            if not path(query(*grid()[i])).exists() or json.loads(p.read_text())['kept']>cap:continue
            w.mkdir(exist_ok=True)
            try:test(i,w,lib,lower,cat)
            except (RuntimeError,ValueError,OverflowError,np.linalg.LinAlgError) as err:
                print('skipped',i,type(err).__name__,str(err)[:130],flush=True)
                (w/'issue-v2.txt').write_text(str(err)[:200])
        if time.monotonic()>end:break
        time.sleep(64)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=236)
    p.add_argument('--lower',type=int,default=40)
    p.add_argument('--cap',type=int,default=4000)
    p.add_argument('--wait',type=float,default=0.)
    a=p.parse_args()
    run(a.start,a.stop,a.lower,a.cap,a.wait)
