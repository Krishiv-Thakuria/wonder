"""Reconstruct an entire season from a measured velocity and a sequence of independent positions."""
from canfind_windows import *
def data(p,ex):
    k=int(p.name.split('-')[1])
    t=pd.read_csv(folder/'measured.csv').set_index('id').loc[k]
    m=pd.read_csv(folder/'points.csv.gz')
    x=m[(m.track==k)&m.expnum.isin(list(map(int,t.expnums.split())))].copy().drop_duplicates('measid')
    if not x.expnum.is_unique:
        # Apply the identical closest-to-track selection used by canfind_validate.
        seed=pd.read_csv(folder/t.source/'targets.csv').set_index('id').loc[k]
        v=vec(seed.ra,seed.dec)
        xy=AS*(vec(x.ra,x.dec)-v)@basis(v)[:2].T
        gap=norm(xy-24*(x.start.to_numpy()-seed.mjd)[:,None]*np.array([seed.vx,seed.vy]))
        x=x.assign(gap=gap).sort_values('gap').drop_duplicates('exposure')
        assert x.gap.max()<.82
        x=x.sort_values('mjd').drop(columns='gap')
    assert len(x)==int(t.n) and x.expnum.is_unique
    obs=pd.read_csv(p/'measure.csv.gz')
    obs=obs[obs.exposure.isin(ex.exposure)]
    y=timed(obs,ex).drop_duplicates('measid')
    y=y[(abs(y.V-t.V)<1.45)&(abs(y.mjd-t.mjd)>.47)].copy()
    return x,y
def solve(x,y,verbose=False):
    if len(y)<2:return []
    records=[]
    o=observer(y.mjd.to_numpy(),'W84')
    t=tdb(y.mjd.to_numpy())
    obs=vec(y.ra,y.dec)
    # Each trial adds one non-anchor position. Test all others without moving the predictions.
    for j,r in y.iterrows():
        q=pd.concat([x,y.loc[[j]]]).sort_values('mjd').reset_index(drop=True)
        f=profile(q,nr=176,nv=13)
        if not len(f) or f.chi.min()>36:continue
        use=f[f.delta<12]
        u=predict(use[statecols].to_numpy(),t-f.epoch.iloc[0],o)[0]
        ds=AS*norm(u-obs)
        z=(ds<.82)&(y.expnum.to_numpy()!=r.expnum)
        order=np.lexsort((use.chi,-z.sum(axis=1)))
        for i in order[:2]:
            ids=set(y.expnum[z[i]])
            if not len(ids):continue
            if any(set(v['extra'])==ids|{r.expnum} for v in records):continue
            h=y[z[i]].assign(gap=ds[i,z[i]]).sort_values('gap').drop_duplicates('expnum')
            total=pd.concat([q,h]).sort_values('mjd').reset_index(drop=True)
            b=profile(total,nr=320,nv=21)
            if not len(b) or b.chi.min()>max(32,4*len(total)):continue
            w=b.iloc[0]
            g=b[b.delta<9]
            rec=dict(key=r.expnum,n=len(total),nights=(total.mjd-.6).astype(int).nunique(),days=np.ptp(total.mjd.to_numpy()),
                extra=sorted(ids|{r.expnum}),rms=w.rms,max=w['max'],chi=w.chi,range_lo=g.r.min(),range_hi=g.r.max(),hmin=g.H.min(),hmax=g.H.max(),r=w.r,H=w.H,
                prediction=h.gap.max(),epoch=w.epoch,**{col:w[col] for col in statecols})
            records.append(rec)
            if verbose:print(rec)
    return records
def run():
    ex=all_visits()
    for p in sorted(folder.glob('window-*')):
        if not (p/'measure.csv.gz').exists():continue
        if (folder/'stop').exists() or (ROOT/'halt').exists():return
        z=p/'solutions.csv'
        if z.exists() or (p/'empty').exists():continue
        x,y=data(p,ex)
        if len(y)>90:print(p.name,'dense',len(y),flush=True);continue
        a=solve(x,y)
        print(p.name,len(x),len(y),len(a),'trials',flush=True)
        if not a:
            (p/'empty').touch()
            continue
        u=pd.DataFrame(a).sort_values(['n','chi'],ascending=[False,True])
        u.to_csv(z,index=False)
        print(u.iloc[:3,:14].round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
