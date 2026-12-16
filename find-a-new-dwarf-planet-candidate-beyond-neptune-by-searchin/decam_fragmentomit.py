"""Omit each physical night, rebuilding the bound grid on the remaining nights."""
from decam_fragmentextend import *
def packet(p,ex,j=0):
    x=pd.read_csv(p/'motion.csv')
    a=pd.read_csv(p/'options.csv').iloc[j]
    file=p/'nearby'/'measure.csv.gz'
    if not file.exists():file=p.parent/'nearby'/'measure.csv.gz'
    y=pd.read_csv(file)
    z=timed(y[y.measid.isin(a.extras.split())],ex)
    d=pd.concat([x,z]).sort_values('mjd').reset_index(drop=True)
    assert d.expnum.is_unique and len(d)==a.n
    return d
def test(d):
    rows=[]
    night=(d.mjd-.6).astype(int)
    for omit in [0]+sorted(set(night)):
        a=d[night!=omit]
        b=d[night==omit]
        r=profile(a,nr=428,nv=25)
        if not len(r):continue
        f=r.iloc[0]
        g=Fit(a.mjd,'W84',a.ra,a.dec,a.sig,epoch=f.epoch,limits=(d.mjd.min()-1,d.mjd.max()+1))
        state=f[statecols].to_numpy(float)
        row=dict(omit=omit,n=len(a),test=len(b),lo=r.loc[r.delta<9,'r'].min(),hi=r.loc[r.delta<9,'r'].max(),grid=f.rms)
        if len(b):
            pred=g.evaluate(state,tdb(b.mjd.to_numpy()),observer(b.mjd.to_numpy(),'W84'))[0]
            sep=AS*norm(pred-vec(b.ra,b.dec))
            row.update(gridMed=np.median(sep),gridMax=max(sep))
        try:
            g.solve(state)
            e=elements(g.state)
            row.update(rms=g.rms,dist=e['r'],ecc=e['e'],H=d.V.median()-10*np.log10(e['r']))
            if len(b):
                pos,c,_=g.predict(b.mjd.to_numpy(),'W84')
                z=AS*norm(vec(*pos.T)-vec(b.ra,b.dec))
                row.update(median=np.median(z),worst=max(z),sig=np.sqrt(np.linalg.eigvalsh(c)[:,1]).max())
        except (np.linalg.LinAlgError,ValueError):pass
        rows.append(row)
    return pd.DataFrame(rows)
def live(ex=None):
    if ex is None:ex=all_visits()
    for f in sorted(store.glob('*/track-*/options.csv')):
        if (ROOT/'halt').exists() or (store/'stop').exists():return
        p=f.parent
        if (p/'omit.csv').exists() or pd.read_csv(f).nights.max()<3:continue
        d=packet(p,ex)
        b=test(d)
        if not len(b):continue
        b.to_csv(p/'omit.csv',index=False)
        print(p.parent.name,p.name,len(d),flush=True)
        print(b.round(3).to_string(index=False),flush=True)
if __name__=='__main__':live()
