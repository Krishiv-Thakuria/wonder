"""Check all other-night detections against the profile then fit the expanded data."""
from canfind_extra import *
from scipy.stats import chi2
def follow(a,b,m,ex,w,verbose=True):
    x=m[m.track.isin([a,b])].drop_duplicates('measid')
    s=profile(x)
    s=s[s.delta<9]
    d=timed(pd.read_csv(w/'measure.csv.gz'),ex)
    assert not (set(d.measid)&set(x.measid))
    v=vec(d.ra,d.dec)
    u=predict(s[statecols].to_numpy(),tdb(d.mjd.to_numpy())-s.epoch.iloc[0],observer(d.mjd.to_numpy(),'W84'))[0]
    err=AS*norm(u-v)
    d['best']=err.min(axis=0)
    d['nom']=err[0]
    print(a,'test positions',len(d),flush=True)
    if verbose:print(d[['expnum','mjd','ra','dec','V','sig','best','nom']].round(5).to_string(index=False))
    z=pd.concat([x,d[d.best<.85]]).sort_values('mjd').reset_index(drop=True)
    assert z.expnum.is_unique
    if len(z)==len(x):return
    y=profile(z)
    r=y.iloc[0]
    good=y[y.delta<9]
    print('bound profile dchi<9',np.round([good.r.min(),good.r.max(),good.H.min(),good.H.max()],4),flush=True)
    f=Fit(z.mjd,'W84',z.ra,z.dec,z.sig,epoch=r.epoch)
    f.solve(r[statecols].to_numpy(float))
    f.report()
    print('unconstrained p',chi2.sf(f.chi2,2*len(z)-6),'energy bound',negative(f.state[None])[0],flush=True)
    if verbose:
        g=Fit(z.mjd,'W84',z.ra,z.dec,z.sig,epoch=r.epoch)
        g.state=r[statecols].to_numpy(float)
        vv=g.evaluate(g.state,g.t,g.obs)[0]
        print('best bound',np.round(AS*norm(vv-g.v),3),elements(g.state))
    return z,y,f
if __name__=='__main__':
    ex=all_visits()
    m=measurements(folder/'cones-0',ex)
    for a,b in pairs:
        w=folder/f'extra-{a}'
        if (w/'measure.csv.gz').exists():follow(a,b,m,ex,w)
