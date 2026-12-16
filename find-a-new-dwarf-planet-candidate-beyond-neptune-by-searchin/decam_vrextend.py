"""Recheck VR proposals using the measurement times and leave older short-arc IDs flagged."""
from decam_vrforecast import *
from decam_angularreverse import rank,epochs

def extend(p,ex,c,last,span):
    z=pd.DataFrame()
    table=p/'matches.csv'
    if table.exists():
        a=pd.read_csv(table).sort_values('miss').drop_duplicates('id')
        a=a[(a.miss<.7)&(a['flags']<8)].head(80)
        if len(a):
            w=p/'extensions'
            w.mkdir(exist_ok=True)
            b=measure(a,w)
            if b is None:return False
            z=timed(b[b.exposure.isin(ex.exposure)],ex)
    for k,x in tracks(p):
        if stop():return False
        w=p/('arc-'+k)
        if (w/'summary.csv').exists():continue
        y=x.copy()
        if len(z):
            h=z[z.objectid.isin(a[a.key==k].id)&~z.expnum.isin(x.expnum)&(abs(z.V-x.V.median())<1.13)&(z['flags']<8)&(z.fwhm>.48)]
            s=pd.read_csv(w/'family.csv')
            if len(h):
                t=h.mjd.to_numpy()
                u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
                gaps=AS*norm(u-vec(h.ra,h.dec))
                good=gaps<np.maximum(.32,h.sig.to_numpy()*3.1)
                value=((1.-np.minimum(1.,(gaps/.59)**2))*good).sum(axis=1)
                j=np.argmax(value)
                extra=h[good[j]].assign(dist=gaps[j,good[j]]).sort_values('dist').drop_duplicates('expnum')
                y=pd.concat([x,extra.drop(columns='dist')],ignore_index=True).sort_values('mjd')
        assert y.expnum.is_unique and y.measid.is_unique
        s=profile(y,nr=1180,nv=37)
        if not len(s):continue
        best=s.iloc[0]
        v=s[s.delta<10.]
        f=v.iloc[np.linspace(0,len(v)-1,min(1390,len(v)),dtype=int)]
        y.to_csv(w/'extended.csv',index=False)
        f.to_csv(w/'refined.csv.gz',index=False)
        q=rank(y,c,last,span)
        prior=''
        if q is not None:
            q.to_csv(w/'reverse.csv',index=False)
            prior='|'.join(q[(q.source<.64)&(q.proxy<.59)&(q.chi<3.4*(len(y)*2+4))].body)
        out=dict(tile=int(p.name),key=k,n=len(y),added=len(y)-len(x),nights=(y.mjd-.6).astype(int).nunique(),
                 days=np.ptp(y.mjd.to_numpy()),V=y.V.median(),rms=best.rms,chi=best.chi,r=best.r,
                 H=best.H,Hmin=v.H.min(),Hmax=v.H.max(),prior=prior)
        print(*[round(float(i),3) if isinstance(i,float) else i for i in out.values()],flush=True)
        pd.DataFrame([out]).to_csv(w/'summary.csv',index=False)
    return True

def run(minutes=142):
    ex=all_visits()
    c=Catalog()
    last,span=epochs()
    end=time.monotonic()+minutes*60
    while time.monotonic()<end and not stop():
        for status in sorted(root.glob('*/queried')):
            p=status.parent
            if stop():return
            if (p/'extended').exists():continue
            fresh=(p/'matches.csv').exists() and not (p/'extensions'/'measure.csv.gz').exists()
            if not extend(p,ex,c,last,span):return
            (p/'extended').touch()
            if fresh:time.sleep(99)
        time.sleep(59)

if __name__=='__main__':run()
