"""Hold out later archival visits and predict them from two separated observing seasons."""
from canfind_identify import *
def test(w,y):
    old,g,x=compare(w)
    nominal,cov,_=g.predict(y.mjd.to_numpy(),'W84')
    sep=AS*norm(vec(*nominal.T)-vec(y.ra,y.dec))
    a=y.assign(prera=nominal[:,0],predec=nominal[:,1],sep=sep,formal=np.sqrt(np.linalg.eigvalsh(cov)[:,1]))
    print('other',a[['expnum','mjd','V','ra','dec','sig','sep','formal']].round(5).to_string(index=False))
    z=a[a.sep<1.0].copy()
    if not len(z):return
    b=pd.read_csv(w/'arc.csv',dtype={'code':str}).assign(sig=.16)
    assert not any(abs(b.mjd.to_numpy()[:,None]-z.mjd.to_numpy()).ravel()<3/86400)
    d=pd.concat([b,x[x.extra],z.assign(code='W84')],ignore_index=True)
    f=Fit(d.mjd,d.code,d.ra,d.dec,d.sig,epoch=g.epoch).solve(g.state)
    print('joint',len(d),'archived',len(z)+sum(x.extra),'span',np.ptp(d.mjd.to_numpy()),'rms',f.rms,'worst',norm(f.res).max(),'elements',elements(f.state),flush=True)
    return f,d
if __name__=='__main__':
    for w in sorted((folder/'identify').glob('*')):
        p=folder/f'window-{w.name}'/'measure.csv.gz'
        if not p.exists() or not (w/'new.csv').exists():continue
        y=timed(pd.read_csv(p),all_visits())
        test(w,y)
