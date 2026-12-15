"""Propagate the eight offset tests through the same orbit and omission fits."""
from decaps_report import *
from ztf_extra import offsets
from pixels import project,unproject
from decaps_plus import augment
from sky import elements
def build(w):
    a=pd.read_csv(w/'seeds.csv.gz')
    h=pd.read_csv(w/'hits.csv')
    q,y=augment(data(11),11,16800)
    ext=collect(list(combinations())[5][1],all_visits())
    pool=pd.concat([q,ext],ignore_index=True).sort_values(['mjd','id']).reset_index(drop=True)
    assert (pool.id.values[h.member]==h.id.values).all()
    a=a.iloc[np.unique(h.trial)].copy()
    k=set(' '.join(a.ids).split())|set(h.id)
    d=pool[pool.id.isin(k)][['id','mjd','ra','dec','V','expnum']].copy()
    assert len(d)==len(k)
    assert (np.array([' '.join(row) for row in y.id.to_numpy()[a[keys].values]])==a.ids.values).all()
    a[['ids','epoch']+cols].to_csv(w/'null-seeds.csv.gz',index_label='trial')
    d.to_csv(w/'null-input.csv.gz',index=False)
def run(w,first,stop):
    b=pd.read_csv(w/'null-input.csv.gz',dtype={'expnum':str}).set_index('id')
    s=pd.read_csv(w/'null-seeds.csv.gz').set_index('trial')
    h=pd.read_csv(w/'hits.csv')
    for c in range(first,stop):
        path=w/f'null-{c}.csv'
        if path.exists():continue
        shift=offsets[c]
        done=set()
        stats=[]
        for r in h[h.control==c].itertuples():
            if (ROOT/'halt').exists() or (strip/'stop').exists():return
            seed=s.loc[r.trial]
            ids=seed.ids.split()+[r.id]
            tag=' '.join(sorted(ids) if c==0 else sorted(ids[:-1])+[ids[-1]])
            if tag in done:continue
            done.add(tag)
            d=b.loc[ids].copy()
            if d.mjd.astype(int).nunique()!=5:continue
            ex=' '.join(d.expnum).split()
            if len(set(ex))<len(ex):continue
            if c:
                xy=project(d.loc[[r.id],['ra','dec']].values,center)
                d.loc[r.id,['ra','dec']]=unproject(xy-shift,center)[0]
            d=d.sort_values('mjd')
            z=dict(control=c,trial=r.trial,id=r.id,ids=tag,ok=0,miss=np.nan)
            try:
                lim=(54500.,61800.)
                f=solve(d,seed,lim,site)
                e=elements(f.state)
                z.update(rms=f.rms,r=e['r'],q=e['q'],inc=e['inc'])
                if f.rms<.4 and e['a']>0 and e['q']>5:
                    z['ok']=1
                    errs=[]
                    for j in d.index:
                        g=solve(d.drop(j),seed,lim,site)
                        v=d.loc[j]
                        pos=g.predict([v.mjd],site)[0][0]
                        errs.append(float(AS*norm(vec(*pos)-vec(v.ra,v.dec))))
                    z['miss']=max(errs)
            except (ValueError,OverflowError,np.linalg.LinAlgError):
                z['error']=1
            stats.append(z)
            if len(stats)%40==0:print(c,len(stats),sum(row['ok'] for row in stats),sum(row['miss']<1 for row in stats),flush=True)
        x=pd.DataFrame(stats)
        print('done',c,len(x),sum(x.ok),sum(x.miss<1.),sum((x.miss<1.)&(x.rms<.18)),flush=True)
        x.to_csv(path,index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--build',action='store_true')
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=9)
    z=p.parse_args()
    w=strip/'groups-11-16800'
    if z.build:build(w)
    run(w,z.start,z.stop)
