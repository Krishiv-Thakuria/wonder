"""Check PS1 group times against an empirical visit calendar, then combine both lists."""
from pan_blend import *
from pan_search import trial,fitall,coords
from pan_closer import build
import argparse

root=folder/'calendar'
def distance(times,visits):
    t=np.unique(np.asarray(visits))
    if len(t)<2:raise ValueError('too few times')
    j=np.searchsorted(t,times).clip(1,len(t)-1)
    return np.minimum(abs(t[j]-times),abs(t[j-1]-times))

def sample(i,cap):
    d=prepare(fetch(*fields()[i]))
    x=solo(i)
    d['dt']=distance(d.mjd.to_numpy(),x.mjd)
    keep=d[(d.dt<=.022)&(d.nStackDetections==0)&(d.err<.17)&(d.raMeanErr<.075)&d.V.between(15.5,22.25)]
    # Multi-detection positions have precedence. Singletons are numerous,
    # especially near bright artifacts, so take the fainter end first.
    a=keep.nsmallest(int(cap*.73),'err')
    b=x[x.V.between(17.5,22.25)].nlargest(cap-len(a),'V')
    z=pd.concat([a,b],ignore_index=True).sort_values(['mjd','ra','id']).reset_index(drop=True)
    q=pd.concat([d[d.dt<=.022],x],ignore_index=True).sort_values(['mjd','ra','id']).reset_index(drop=True)
    return q,z,dict(multi=len(d),time=int(sum(d.dt<=.022)),solo=len(x),initial=len(z),n1=len(b),n2=len(a))

def seek(i,cap,link,extra,cat):
    path=root/f'{i:03d}'
    path.mkdir(parents=True,exist_ok=True)
    q,z,s=sample(i,cap)
    field=fields()[i]
    center=field[:2]
    start=time.monotonic()
    print('survey',i,s,flush=True)
    a,n=trial(link,z,center,path/'temp.part',gap=55.,span=1990.,minimum=1.0,projection=lambda a,b:coords(a,b,site))
    if len(a):a=a[np.ptp(z.V.to_numpy()[a[keys].values],axis=1)<1.16].reset_index(drop=True)
    b=fitall(z,a,center,station=site,minimum=34.) if len(a) else a
    s.update(tile=i,counters=n.tolist(),screened=len(a),retained=len(b),predictions=0,hits=[0]*9,results=0)
    if len(b):
        b['ids']=[' '.join(v) for v in z.id.to_numpy()[b[keys].values]]
        h,nt=match(extra,q,b,field,path,window=2050.,station=site,seeds=z)
        s['predictions']=int(nt[1])
        if len(h):
            h=h[h.sep<1.1].copy()
            h['V']=q.V.values[h.member]
            h=h[abs(h.V-np.median(z.V.values[b[keys].values[h.trial,:]],axis=1))<.83]
            s['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            print('hits',i,len(b),s['hits'],flush=True)
            if s['hits'][0]:
                b[b.index.isin(h.trial)].to_csv(path/'test.csv',index_label='trial')
                h.to_csv(path/'hits.csv',index=False)
                r=inspect(b,q,h,cat)
                s['results']=len(r)
                if len(r):
                    r.to_csv(path/'orbits.csv',index=False)
                    q[q.id.isin(' '.join(r.ids).split())].to_csv(path/'positions.csv',index=False)
    s['seconds']=round(time.monotonic()-start,3)
    print('done',i,s['results'],s['seconds'],flush=True)
    (path/'stats.json').write_text(json.dumps(s))

def loop(minutes,cap):
    end=time.monotonic()+minutes*60
    link=build(root)
    extra=predict(root)
    cat=Catalog()
    while True:
        for p in sorted(work.glob('???.json'),key=lambda p:(int(p.stem)<6,-int(p.stem))):
            if (ROOT/'halt').exists() or (root/'stop').exists():return
            if (root/p.stem/'stats.json').exists():continue
            if sum(f.stat().st_size for f in root.rglob('*') if f.is_file())>75e6:return
            seek(int(p.stem),cap,link,extra,cat)
        if time.monotonic()>=end:return
        time.sleep(49)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--cap',type=int,default=9100)
    p.add_argument('--minutes',type=float,default=0.)
    a=p.parse_args()
    loop(a.minutes,a.cap)
