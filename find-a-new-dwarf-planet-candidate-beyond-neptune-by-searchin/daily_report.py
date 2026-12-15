"""Recheck previously unknown Virgo positions and avoid duplicate observations."""
from daily_resolve import *
from daily_alerts import targets,predict
from rubin_prior import sources
from sky import elements
def freeze():
    a=pd.read_csv(root/'states.csv')
    a.to_csv(dest/'fresh-states.csv',index=False)
    b=pd.read_csv(root/'anonymous.csv')
    b.to_csv(dest/'fresh-anonymous.csv',index=False)
    frames=[]
    visits=[]
    for name in targets:
        key=name.replace(' ','_')
        frames.append(pd.read_csv(root/f'{key}-old.csv').assign(label=name))
        p=root/f'{key}-alerts.csv'
        if p.exists():visits.append(pd.read_csv(p).assign(label=name))
    pd.concat(frames,ignore_index=True).to_csv(dest/'fresh-mpc.csv',index=False)
    pd.concat(visits,ignore_index=True).to_csv(dest/'fresh-alerts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
def fit(a,z,balanced=False):
    sig=np.where(a.code=='T09',.10,.16)
    if balanced:
        n=a.groupby(['code',a.mjd.astype(int)]).mjd.transform('size').values
        sig=np.sqrt(sig**2+.07**2*n)
    g=Fit(a.mjd,a.code,a.ra,a.dec,sig,epoch=z.epoch,limits=(61050.,61190.))
    return g.solve(z[cols].to_numpy(float))
def summarize(p,x,z,report=True):
    g=fit(p,z)
    if len(x)==0:return None
    # Retain the MPC version whenever the alert time matches.
    r=predict(z.name,p,z,x.drop(columns=['resid','unc','existed']))
    assert np.array_equal(r.existed,x.existed)
    np.testing.assert_allclose(r.resid,x.resid,atol=.002)
    assert x.visit.is_unique and x.measurement_id.is_unique
    v=x[~x.existed].copy()
    print(z.name,'extra',len(v),'nights',v.utc.astype(int).nunique(),'max error',round(v.resid.max(),4),'median',round(v.resid.median(),4),flush=True)
    if not len(v):return None
    mix=pd.concat([p,v.rename(columns={'mjd':'tai','utc':'mjd'}).assign(code='X05')],ignore_index=True)
    results=[]
    for option in [False,True]:
        h=fit(mix,z,option)
        print('balanced',option,'n',len(mix),'days',round(np.ptp(mix.mjd),4),'rms',round(h.rms,4),'max',round(norm(h.res).max(),4),
              'r',round(elements(h.state)['r'],3),'q',round(elements(h.state)['q'],3),flush=True)
        mask=mix.mjd.astype(int)
        for day in np.unique(v.utc.astype(int)):
            train=mix[mask!=day]
            test=mix[(mask==day)&mix.visit.notna()]
            y=fit(train,z,option)
            rd,c,_=y.predict(test.mjd.to_numpy(),'X05')
            err=AS*norm(vec(*rd.T)-vec(test.ra,test.dec))
            results.append(dict(label=z.name,balanced=int(option),day=day,n=len(test),med=np.median(err),worst=max(err),sig=np.sqrt(np.linalg.eigvalsh(c)[:,1]).max()))
    return pd.DataFrame(results)
def run(save=False):
    if save:freeze()
    init=pd.read_csv(dest/'fresh-states.csv').set_index('label')
    mpc=pd.read_csv(dest/'fresh-mpc.csv',dtype={'code':str})
    v=pd.read_csv(dest/'fresh-alerts.csv.gz')
    earlier=pd.read_csv(dest/'fresh-anonymous.csv')
    w,a=sources()
    print('Cerati ID overlap',sum(v.measurement_id.isin(a.diaSourceId)),flush=True)
    assert len(v)==v.measurement_id.nunique()
    for k,x in earlier.groupby('label'):
        q=mpc[(mpc.label==k)&(mpc.code=='X05')]
        j=abs(x.mjd.to_numpy()[:,None]-q.mjd.to_numpy()).argmin(axis=1)
        assert len(np.unique(j))==len(x)
        y=q.iloc[j]
        assert max(abs(x.mjd.to_numpy()-y.mjd.to_numpy()))<.000001
        assert max(AS*norm(vec(x.ra,x.dec)-vec(y.ra,y.dec)))<.001
        print(k,len(x),'anonymous duplicates',x.name.unique().tolist(),flush=True)
    out=[]
    for name in targets:
        z=init.loc[name]
        b=mpc[mpc.label==name].sort_values('mjd')
        d=v[v.label==name].sort_values('utc')
        if not len(d):continue
        data=summarize(b,d,z)
        if data is not None:out.append(data)
    results=pd.concat(out,ignore_index=True)
    print(results.round(3).to_string(index=False))
    if save:results.to_csv(dest/'fresh-withheld.csv',index=False)
    else:
        q=pd.read_csv(dest/'fresh-withheld.csv')
        np.testing.assert_allclose(results.worst,q.worst,atol=.002)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
