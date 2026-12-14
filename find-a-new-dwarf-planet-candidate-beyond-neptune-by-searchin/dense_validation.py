"""Screen all candidates supported on new nights. Refit after removing each night.

The fast pass uses elliptic drift and approximate state corrections.
Only the last pass uses the multi-planet model with full derivatives.
"""
import argparse,time
import pandas as pd,numpy as np
from sky import AS,vec,norm,observer,tdb,elements
from survey_api import ROOT
from season_fifth import refine,predict
from quartet_profile import grid,build
from orbit import Fit
from known import Catalog
from survey_expected import exact

dest=ROOT/'dense28'
out=dest/'validation'


def trials(a):
    # Keep the association with every single proposed extra separately.
    # Also try all positions together. Deduplicate identical sets.
    seen=set()
    for r in a[a.extra>0].itertuples():
        extra=r.more.split()
        for addition in [[x] for x in extra]+[extra]:
            ids=r.ids.split()+addition
            key=tuple(sorted(ids))
            if key in seen:continue
            seen.add(key)
            yield dict(seed=r.seed,ids=' '.join(ids),n=len(ids),span=r.span,H0=r.H,r0=r.r)


def holdout(d,epoch,state):
    """Delete every measurement on the same night before predicting it."""
    t=d.mjd.to_numpy()
    f=Fit(t,'W84',d.ra.values,d.dec.values,.2,epoch=epoch).solve(state)
    e=elements(f.state)
    rec=dict(rms=f.rms,maximum=max(norm(f.res)),H=np.median(d.V.values-5*np.log10(e['r']*norm(f.state[:3]-f.obs))),**e)
    if e['a']<=0 or e['q']<10 or f.rms>.25:return rec
    groups=np.cumsum(np.diff(t,prepend=t[0])>.4)
    missed=[]
    for j in np.unique(groups):
        use=groups!=j
        a=d[use]
        g=Fit(a.mjd.values,'W84',a.ra.values,a.dec.values,.20,epoch=epoch,
              limits=(min(t),max(t))).solve(f.state)
        xy,_,_=g.predict(t[~use],'W84')
        missed.extend(AS*norm(vec(*xy.T)-vec(d.ra.values[~use],d.dec.values[~use])))
    rec.update(hold=max(missed),nights=len(np.unique(groups)),epoch=epoch,
               **dict(zip(['x','y','z','vx','vy','vz'],f.state)))
    return rec


def fit_sets(f,cat,x,group):
    idx=np.array([x.index.get_indexer(s.split()) for s in group.ids])
    assert idx.min()>=0
    k=idx.shape[1]
    base=idx[:,:4]
    t0,st,_,_,_=grid(f,x,base)
    assert np.isfinite(st).all()
    ts=x.mjd.values[idx]
    t,ix=np.unique(ts,return_inverse=True)
    ix=ix.reshape(idx.shape)
    o=observer(t,'W84')[ix]
    dt=tdb(t)[ix]-t0[:,None]
    pos=vec(x.ra.values[idx],x.dec.values[idx])
    best,rms=refine(st,dt,o,pos)
    group=group.copy()
    group['rms2']=rms
    group['r2']=norm(best[:,:3])
    good=np.flatnonzero((rms<.28)&(group.r2>27))
    # Require an independent prediction for each member with a
    # constrained two-body fit before spending time on full refits.
    worst=np.zeros(len(good))
    for j in range(k):
        if not len(good):break
        use=np.arange(k)!=j
        b,err=refine(best[good].copy(),dt[good][:,use],o[good][:,use],pos[good][:,use])
        u=predict(b,dt[good,j:j+1],o[good,j:j+1])[0][:,0]
        worst=np.maximum(worst,norm(u-pos[good,j])*AS)
    group['held2']=np.nan
    group.loc[group.index[good],'held2']=worst
    keep=good[worst<1.15]
    data=[]
    for i in keep:
        q=x.iloc[idx[i]].sort_values('mjd')
        try:
            row=holdout(q,t0[i],best[i])
            if row.get('hold',np.inf)<1.:
                name,delta=cat.near(q.mjd.iloc[0],'W84',q.ra.iloc[0],q.dec.iloc[0],1)[0]
                row.update(nearest=name,sep=delta)
                if delta<600:
                    xy,_=exact(cat,np.flatnonzero(cat.name==name)[0],q.mjd.values)
                    row['catalogMax']=max(AS*norm(vec(*xy.T)-vec(q.ra,q.dec)))
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            row={'failure':str(exc)[:80]}
        data.append(dict(i=group.index[i],**row))
    if data:group=group.join(pd.DataFrame(data).set_index('i'))
    return group


def check(f,cat,x,path,target):
    t=time.monotonic()
    a=pd.read_csv(path)
    rec=list(trials(a))
    tmp=target.with_suffix('.part')
    if not rec:
        tmp.write_text('seed,ids,n,span,H0,r0,rms2,r2,held2\n')
        tmp.replace(target)
        return
    b=pd.DataFrame(rec)
    ids=set(' '.join(b.ids).split())
    xx=x.loc[sorted(ids)].copy()
    z=pd.concat([fit_sets(f,cat,xx,g) for n,h in b.groupby('n')
                 for j in range(0,len(h),500) for g in [h.iloc[j:j+500]]])
    z.to_csv(tmp,index=False)
    tmp.replace(target)
    print(target.parent.name,path.stem,'sets',len(z),'full',sum(z.held2<1.15),
          'pass',sum(z.hold<1) if 'hold' in z else 0,'seconds',round(time.monotonic()-t,2),flush=True)


def collect():
    results=[]
    for b in ['gri','z']:
        tables=[]
        for path in sorted((out/b).glob('block-*.csv')):
            x=pd.read_csv(path)
            if len(x):tables.append(x.assign(block=path.stem))
        if not tables:continue
        a=pd.concat(tables,ignore_index=True)
        a['band']=b
        results.append(a)
        print(b,'blocks',len(list((out/b).glob('block-*.csv'))),'trials',len(a),
              'screened',a.held2.notna().sum(),'full',sum(a.held2<1.15),
              'failed',sum(a.failure.notna()) if 'failure' in a else 0,'passed',sum(a.hold<1) if 'hold' in a else 0)
    if not results:return
    a=pd.concat(results,ignore_index=True)
    if 'hold' not in a:return
    w=a[a.hold<1].copy()
    w['key']=w.ids.str.split().apply(lambda z:' '.join(sorted(z)))
    w=w.sort_values('hold').drop_duplicates('key')
    w.to_csv(out/'passing.csv',index=False)
    print('distinct',len(w),'known',sum(w.catalogMax<1.) if 'catalogMax' in w else 0)
    print(w[['band','block','seed','r','H','rms','hold','sep']].head(10).round(4).to_string(index=False))


def run(minutes):
    out.mkdir(exist_ok=True)
    f=build(out/'grid.so')
    cat=Catalog()
    x=pd.read_csv(dest/'all.csv.gz',usecols=['id','mjd','ra','dec','V','mag']).set_index('id')
    assert x.index.is_unique
    end=time.monotonic()+minutes*60
    while True:
        for b in ['gri','z']:
            where=out/b
            where.mkdir(exist_ok=True)
            for marker in sorted((ROOT/'blocks28'/b).glob('*/profiles/block-*.json')):
                path=marker.with_suffix('.csv')
                target=where/path.name
                if target.exists():continue
                if (ROOT/'halt').exists():return
                check(f,cat,x,path,target)
        if time.monotonic()>=end or (dest/'z-result.csv').exists() or (ROOT/'halt').exists():break
        time.sleep(35)
    collect()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--summary',action='store_true')
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    if a.summary:collect()
    else:run(a.minutes)
