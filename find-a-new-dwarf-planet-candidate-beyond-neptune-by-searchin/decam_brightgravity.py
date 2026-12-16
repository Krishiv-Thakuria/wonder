"""Resolve candidate triplets into individual measurements and withhold the third group."""
from decam_brighttriples import *
from canfind_chain import residual
from canfind_validate import rate
def acquire(p,name='trio',threshold=4.5):
    w=p/name
    w.mkdir(exist_ok=True)
    a=prepare(p)
    t=pd.read_csv(p/'predicted.csv')
    b=t[t.miss<threshold].copy()
    names=set(b[['seed','other','third']].to_numpy().ravel())
    a=a[a.id.isin(names)]
    if not len(a):return
    assert len(a)==len(names) and len(a)<=152 and a.ndet.sum()<2400
    if (ROOT/'halt').exists():return
    b.to_csv(w/'nominations.csv',index=False)
    measure(a,w)
def assess_trios(p,ex,name='trio'):
    w=p/name
    a=pd.read_csv(w/'nominations.csv')
    y=pd.read_csv(w/'measure.csv.gz')
    y=timed(y[y.exposure.isin(ex.exposure)],ex).assign(code='W84')
    idx=ex.set_index('exposure')
    y['width']=y.fwhm/idx.loc[y.exposure,'fwhm'].to_numpy()
    x=pd.read_csv(p/'motion.csv')
    epoch=pd.read_csv(p/'family.csv').epoch.iloc[0]
    rows=[]
    for i,r in a.iterrows():
        if (ROOT/'halt').exists():raise SystemExit
        h=y[y.objectid.isin([r.seed,r.other])]
        z=y[y.objectid==r.third]
        b=pd.concat([x,h])
        d=pd.concat([b,z])
        if h.objectid.nunique()!=2 or not len(z) or not d.expnum.is_unique:continue
        assert not set((b.mjd-.6).astype(int))&set((z.mjd-.6).astype(int))
        f=Fit(b.mjd,'W84',b.ra,b.dec,b.sig,epoch=epoch,limits=(55000.,62000.)).solve(r[statecols].to_numpy(float))
        err,sig=residual(f,z)
        g=Fit(d.mjd,'W84',d.ra,d.dec,d.sig,epoch=epoch,limits=(55000.,62000.)).solve(f.state)
        el=elements(g.state)
        s=pd.concat([h,z])
        if i==0:
            m=h[h.objectid==r.seed]
            if len(m)>1:
                u=rate(m,idx)
                pos=g.predict(m.mjd.to_numpy(),'W84')[0]
                v=rate(m.assign(ra=pos[:,0],dec=pos[:,1]),idx)
                print('observations',len(m),'time',u['span'],'measured',u['vx'],u['vy'],'error',u['err'],'prediction',v['vx'],v['vy'],flush=True)
        rows.append(dict(i=i,seed=r.seed,other=r.other,third=r.third,n=len(d),miss=r.miss,train=max(norm(f.res[len(x):])),
          test=max(err),sig=max(sig),width=s.width.between(.48,1.85).all(),dV=max(abs(s.V-x.V.median())),rms=g.rms,chi=g.chi2,
          extra=max(norm(g.res[len(x):])),e=el['e'],r=el['r'],H=x.V.median()-10*np.log10(el['r'])))
    a=pd.DataFrame(rows)
    print(a.round(4).to_string(index=False),flush=True)
    return a
if __name__=='__main__':
    assess_trios(base,all_visits()).to_csv(base/'trio'/'summary.csv',index=False)
