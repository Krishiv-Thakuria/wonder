"""Look for coherent motion in additional stares on independent nights."""
from decam_fragmentfollow import *
from canfind_profile import predict,statecols
from orbit import Fit
from sky import elements
def distances(s,y):
    t=y.mjd.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    return AS*norm(u-vec(y.ra,y.dec))
def solve(p,y):
    x=pd.read_csv(p/'motion.csv')
    s=pd.read_csv(p/'family.csv')
    z=y[abs(y.V-x.V.median())<1.2].copy()
    if not len(z):return []
    ds=distances(s,z)
    z=z[ds.min(axis=0)<60].copy()
    if not len(z):return []
    ds=distances(s,z)
    hits=ds<1.48
    count=hits.sum(axis=1)
    score=count-.15*(ds*hits).sum(axis=1)
    seen=set()
    attempts=[]
    # Include single substantial groups even when the sampled orbit grid is sparse.
    for name,g in z.groupby('objectid'):
        if len(g)>=3 and g.expnum.is_unique:attempts.append(g)
    for k in np.argsort(-score):
        if not count[k] or len(attempts)>=18:break
        g=z.assign(gap=ds[k])[hits[k]].sort_values('gap').drop_duplicates('expnum')
        if set(g.measid)<=seen:continue
        seen.update(g.measid)
        attempts.append(g)
    rows=[]
    tried=set()
    for q in attempts:
        if (ROOT/'halt').exists():raise SystemExit
        for step in range(3):
            names=tuple(sorted(q.measid))
            if names in tried:break
            tried.add(names)
            d=pd.concat([x,q]).sort_values('mjd').reset_index(drop=True)
            if not d.expnum.is_unique:break
            f=profile(d,nr=515,nv=23)
            if not len(f) or f.chi.min()>max(55.,5*len(d)):break
            a=f[f.delta<9]
            dist=distances(a.iloc[:500],z)
            count=(dist<.71).sum(axis=1)
            i=np.argmax(count-.03*a.delta.to_numpy()[:len(count)])
            h=z.assign(gap=dist[i])[dist[i]<.71].sort_values('gap').drop_duplicates('expnum')
            r=a.iloc[0]
            rows.append(dict(n=len(d),nights=(d.mjd-.6).astype(int).nunique(),span=np.ptp(d.mjd.to_numpy()),rms=r.rms,chi=r.chi,
                hi=a.r.max(),lo=a.r.min(),hmin=a.H.min(),hmax=a.H.max(),H=r.H,epoch=r.epoch,
                extras=' '.join(names),**{k:r[k] for k in statecols}))
            if len(h)<=len(q):break
            q=h
    if not rows:
        print(p.parent.name,p.name,'no matches',len(attempts),flush=True)
        return []
    a=pd.DataFrame(rows).sort_values(['nights','n','chi'],ascending=[False,False,True])
    a.to_csv(p/'options.csv',index=False)
    print(p.parent.name,p.name,'trials',len(attempts),'base',len(x),'accepted',len(a),flush=True)
    print(a.iloc[:4,:10].round(4).to_string(index=False),flush=True)
    return a
def fit(w,ex):
    m=pd.read_csv(w/'nearby'/'measure.csv.gz')
    y=timed(m[m.exposure.isin(ex.exposure)],ex)
    for p in ([w] if w.name.startswith('track-') else sorted(w.glob('track-*'))):
        if (p/'family.csv').exists() and (p/'plan.csv').exists():solve(p,y)
def watch(minutes):
    ex=all_visits()
    end=time.monotonic()+60*minutes
    while True:
        if (ROOT/'halt').exists() or (store/'stop').exists():return
        for f in sorted(store.glob('**/nearby/measure.csv.gz')):
            w=f.parent.parent
            if (w/'extended').exists():continue
            fit(w,ex)
            (w/'extended').touch()
        if time.monotonic()>end:return
        time.sleep(50)
if __name__=='__main__':watch(122)
