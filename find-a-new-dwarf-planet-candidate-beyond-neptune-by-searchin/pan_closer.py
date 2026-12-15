"""Recover objects closer than the initial 52 au cut using all seasons."""
import ctypes as ct,subprocess,time,json,argparse
from pathlib import Path
import pandas as pd,numpy as np
from pan_search import ROOT,folder,fetch,prepare,site,coords,cols,keys,fitall,trial,match,predict,inspect,Catalog,dest,out

where=folder/'closer'


def build(where=where):
    where.mkdir(exist_ok=True,parents=True)
    s=Path('ztf_sparse.cpp').read_text()
    s=s.replace('cnt[0]++;','if(abs(a.m-b.m)>1.35)continue;cnt[0]++;')
    s=s.replace('cnt[2]++;','if(abs(c.m-b.m)>1.35 || abs(c.m-a.m)>1.35)continue;cnt[2]++;')
    s=s.replace('#include "middle_pair.cpp"',Path('middle_pair.cpp').read_text())
    s=s.replace('#include "survey_seasons.cpp"',Path('survey_seasons.cpp').read_text())
    assert s.count('static bool profile(')==1
    for old,new in [('1./51.','1./34.'),('1./54.','1./35.'),('1./49.','1./32.'),('86+2.','122+2.')]:
        assert old in s
        s=s.replace(old,new)
    so=where/'near.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',so],input=s,text=True,check=True)
    f=ct.CDLL(str(so.resolve())).edge_pair
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*3
    f.restype=ct.c_int
    return f


def one(i,lib,cat):
    t=time.monotonic()
    r=json.loads((dest/f'{i:03d}'/'stats.json').read_text())
    field=r['ra'],r['dec'],r['radius']
    center=field[:2]
    w=where/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    d=prepare(fetch(*field))
    # Allow mixed-band groups, but require better astrometry than the
    # main survey. A second pass includes nearby objects at 35 to 53 au.
    z=d[(d.nStackDetections==0)&d.V.between(15.5,21.9)&(d.raMeanErr<.065)&(d.err<.17)].reset_index(drop=True)
    if len(z)>13000:raise ValueError(('initial count',len(z)))
    print('start',i,len(d),len(z),flush=True)
    a,n=trial(lib[0],z,center,w/'part.tmp',gap=65.,span=1980.,minimum=.8,projection=lambda a,b:coords(a,b,site))
    if len(a):a=a[np.ptp(z.V.to_numpy()[a[keys].values],axis=1)<1.35].reset_index(drop=True)
    q=fitall(z,a,center,station=site,minimum=34.) if len(a) else a
    if len(q):
        q=q[q.r<53.].reset_index(drop=True)
        q['ids']=[' '.join(v) for v in z.id.to_numpy()[q[keys].values]]
    stats=dict(tile=i,selected=len(z),counts=n.tolist(),colors=len(a),refined=len(q),tests=0,hits=[0]*9,results=0)
    if len(q):
        q.to_csv(w/'seeds.csv.gz',index=False)
        h,c=match(lib[1],d,q,field,w,window=2050.,station=site,seeds=z)
        stats['tests']=int(c[1])
        if len(h):
            h=h[h.sep<1.5].copy()
            stats['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            h.to_csv(w/'hits.csv',index=False)
            if len(h):
                u=inspect(q,d,h,cat)
                stats['results']=len(u)
                if len(u):
                    u.to_csv(w/'orbits.csv',index=False)
                    d[d.id.isin(' '.join(u.ids).split())].to_csv(w/'positions.csv',index=False)
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stats))
    tmp.replace(w/'stats.json')
    print('done',i,len(q),stats['hits'],stats['results'],round(time.monotonic()-t,2),flush=True)


def run(minutes):
    lib=build(),predict(where)
    cat=Catalog()
    end=time.monotonic()+minutes*60
    skipped=set()
    while True:
        for p in sorted(dest.glob('*/stats.json'),key=lambda p:(p.parent.name!='005',p.parent.name)):
            if (ROOT/'halt').exists() or (where/'stop').exists():return
            if (where/p.parent.name/p.name).exists() or p in skipped:continue
            try:one(int(p.parent.name),lib,cat)
            except (ValueError,RuntimeError) as e:
                skipped.add(p)
                print('skip',p.parent.name,str(e)[:120],flush=True)
        if time.monotonic()>=end:return
        time.sleep(50)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run(p.parse_args().minutes)
