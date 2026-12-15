"""Two independent ways to seed a PS1 search from few-detection means."""
import argparse,time,json
import pandas as pd,numpy as np
from pan_fields import fields,dest,fetch,prepare,folder,ROOT,AS,norm,vec
from ztf_tracks import build as quartet,match as scan,groups,coords,keys
from ztf_sparse import build as edge,trial,fitall,seasons
from ztf_extra import build as predict,match,cols
from orbit import Fit
from sky import elements
from known import Catalog
from scipy.spatial import cKDTree

site='F51'
out=folder/'search'


def model(x,r,limits,site=site):
    f=Fit(x.mjd.values,site,x.ra.values,x.dec.values,.14,epoch=r.epoch,limits=limits)
    return f.solve(r[cols].values.astype(float))


def inspect(a,d,h,cat,site=site):
    s=[]
    m=d.set_index('id')
    done=set()
    t=d.mjd.values
    dates,inverse=np.unique(t,return_inverse=True)
    # Start with the strongest additional nights. A later initial
    # quartet of the same object can otherwise dominate the output.
    h=h[h.control==0].copy()
    size=h.groupby('trial').size()
    for k in size.sort_values(ascending=False).index:
        z=h[h.trial==k]
        r=a.iloc[k]
        ids=r.ids.split()
        if any(set(ids)<=row for row in done):continue
        seed=m.loc[ids]
        found=list(z.sort_values('sep').id)
        for extra in [found]+([[key] for key in found] if len(found)>1 else []):
            key=frozenset(ids+extra)
            if any(key<=row for row in done):continue
            q=m.loc[ids+extra].sort_values('mjd')
            done.add(key)
            try:
                limits=(min(t)-1,max(t)+1)
                f=model(q,r,limits,site)
                e=elements(f.state)
                if e['a']<=0 or e['q']<5 or f.rms>.4:continue
                # Add other dates with no new brightness or name constraint.
                pos,c,_=f.predict(dates,site)
                err=AS*norm(vec(*pos.T)[inverse]-vec(d.ra,d.dec))
                add=d[(err<.85)&(~d.id.isin(q.index))].id
                if len(add):
                    q2=m.loc[list(q.index)+list(add)].sort_values('mjd')
                    g=model(q2,r,limits,site)
                    if g.rms<.35:
                        f,q=g,q2
                        e=elements(f.state)
                        done.add(frozenset(q.index))
                misses=[]
                for day in q.mjd.astype(int).unique():
                    part=q[q.mjd.astype(int)==day]
                    g=model(q[q.mjd.astype(int)!=day],r,limits,site)
                    pos,_,_=g.predict(part.mjd.values,site)
                    misses.append(max(AS*norm(vec(*pos.T)-vec(part.ra,part.dec))))
                near=cat.near(q.mjd.iloc[0],site,q.ra.iloc[0],q.dec.iloc[0],1)[0]
                record=dict(trial=int(k),members=len(q),nights=len(misses),
                            span=np.ptp(q.mjd),seasons=len(np.unique(seasons(q.mjd.values,q.ra.iloc[0]))),
                            rms=f.rms,hold=max(misses),H=np.median(q.V-5*np.log10(e['r']*norm(f.state[:3]-f.obs))),
                            dV=np.ptp(q.V),nearest=near[0],sep=near[1],
                            ids=' '.join(q.index),epoch=f.epoch,**dict(zip(cols,f.state)),**e)
                s.append(record)
                print('case',k,len(q),'nights',len(misses),'days',round(record['span'],1),'rms',round(f.rms,3),
                      'hold',round(max(misses),3),'r',round(e['r'],3),'H',round(record['H'],3),near,flush=True)
                if len(extra)>1:break
            except (ValueError,np.linalg.LinAlgError,OverflowError):continue
    return pd.DataFrame(s)


def runone(w,lib,cat):
    f,g,p=lib
    r=json.loads((w/'stats.json').read_text())
    field=(r['ra'],r['dec'],r['radius'])
    center=field[:2]
    d=prepare(fetch(*field))
    t0=time.monotonic()
    assert len(d)==r['kept']
    j=r['tile']
    w=out/f'{j:03d}'
    w.mkdir(exist_ok=True,parents=True)
    z=d[(d.nStackDetections==0)&(d.nfilters==1)&(d.V<22.65)&(d.V>15.5)&(d.err<.2)].copy()
    if len(z)>13500:z=z[z.raMeanErr<.065]
    if len(z)>20000:raise ValueError('too many initial positions')
    print('start',j,len(d),len(z),flush=True)
    # Binning is for quartet enumeration only. Restore the measured
    # epoch of every member before fitting or testing a prediction.
    b=z.copy()
    b['mjd']=np.rint(b.mjd*4320.)/4320.
    x,q,n=scan(f,b,center,126,w,site)
    x['mjd']=d.set_index('id').loc[x.id].mjd.values
    gr=groups(q,x)
    v=x.iloc[q.member].reset_index(drop=True)
    v['group']=q.group
    v['support']=q.support
    v['r0']=1./q.g
    v.to_csv(w/'members.csv',index=False)
    gr.to_csv(w/'groups.csv',index=False)
    print('window',j,n.tolist(),'groups',len(gr),round(time.monotonic()-t0,2),flush=True)
    if len(gr):print(gr.head(4).round(3).to_string(index=False),flush=True)
    y=z.reset_index(drop=True)
    q,c=trial(g,y,center,w/'part.tmp',gap=60.,span=1980.,minimum=1.4,projection=lambda a,b:coords(a,b,site))
    if len(q):q=q[np.ptp(y.V.to_numpy()[q[keys].values],axis=1)<1.35].reset_index(drop=True)
    a=fitall(y,q,center,station=site,minimum=52.) if len(q) else q
    print('edge',j,c.tolist(),'photometry',len(q),'seeds',len(a),round(time.monotonic()-t0,2),flush=True)
    stats=dict(tile=j,raw=r['raw'],kept=len(d),initial=len(z),window=n.tolist(),groups=len(gr),edge=c.tolist(),
               colors=len(q),refined=len(a),tested=0,hits=[0]*9,results=0)
    if len(a):
        a['ids']=[' '.join(u) for u in y.id.to_numpy()[a[keys].values]]
        a.to_csv(w/'seeds.csv.gz',index=False)
        hits,nt=match(p,d,a,field,w,window=2050.,station=site,seeds=y)
        stats['tested']=int(nt[1])
        if len(hits):
            h=hits[hits.sep<1.5].copy()
            stats['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            h.to_csv(w/'hits.csv',index=False)
            if len(h):
                u=inspect(a,d,h,cat)
                stats['results']=len(u)
                if len(u):
                    u.to_csv(w/'orbits.csv',index=False)
                    d[d.id.isin(' '.join(u.ids).split())].to_csv(w/'positions.csv',index=False)
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stats))
    tmp.replace(w/'stats.json')
    print('done',j,len(a),stats['hits'],stats['results'],round(time.monotonic()-t0,2),flush=True)


def run(minutes):
    end=time.monotonic()+60*minutes
    lib=quartet(out),edge(out),predict(out)
    cat=Catalog()
    skip=set()
    while True:
        for p in sorted(dest.glob('*/stats.json')):
            if (out/p.parent.name/p.name).exists() or p in skip:continue
            if (ROOT/'halt').exists() or (out/'stop').exists():return
            try:runone(p.parent,lib,cat)
            except (RuntimeError,ValueError) as e:
                print('skip',p.parent.name,str(e)[:140],flush=True)
                skip.add(p)
        if time.monotonic()>=end:return
        time.sleep(45)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    run(p.parse_args().minutes)
