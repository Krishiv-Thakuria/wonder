"""Test a potential 2025 counterpart to the four X05 positions on tile 38."""
from daily_fourfit import *
from known import intersections
from sky import lonlat,basis
def observations():
    obs=read()
    x=obs[np.char.strip(obs['name'])==b'RL025Qf']
    a=pd.read_csv('measurements/winter-38-positions.csv')
    d=pd.DataFrame(dict(utc=x['mjd'],ra=x['ra'],dec=x['dec'],mag=x['mag'],V=x['mag']+
                 pd.Series(x['band'].astype(str)).map(colors).fillna(.2),id=x['line'].astype(str),source='RL025Qf'))
    b=a[['utc','ra','dec','mag','V']].copy()
    b['source']='tile38';b['id']=a.measurement_id.astype(str)
    return pd.concat([d,b],ignore_index=True).sort_values('utc').reset_index(drop=True)
def fit(t,z):
    f=Fit(t.utc,'X05',t.ra,t.dec,.13,epoch=z.epoch,limits=(60600.,61500.))
    return f.solve(z[cols].to_numpy(float))
def test(d,save=False):
    z=pd.read_csv('measurements/winter-38-fit.csv').iloc[0]
    old=d[d.source=='tile38']
    extra=d[d.source=='RL025Qf']
    f=fit(old,z)
    sky,c,rho=f.predict(extra.utc.to_numpy(),'X05')
    target=vec(extra.ra,extra.dec)
    resid=np.einsum('ijk,ik->ij',basis(target)[:,:2],vec(*sky.T)-target)*AS
    print('earlier predicted offset',resid.round(3),'sigma major',np.sqrt(np.linalg.eigvalsh(c)[:,1]).round(3),flush=True)
    g=fit(d,z)
    e=elements(g.state)
    print('joint',g.rms,'largest',norm(g.res).max(),'orbit', {k:round(float(v),5) for k,v in e.items()},flush=True)
    x=d.copy();x['residual']=norm(g.res)
    _,_,dist=g.predict(x.utc.to_numpy(),'X05')
    x['H']=x.V-5.*np.log10(e['r']*dist)
    x['day']=np.floor(x.utc).astype(int)
    for day,part in x.groupby('day'):
        h=fit(d[x.day!=day],z)
        rd,c,_=h.predict(part.utc.to_numpy(),'X05')
        offset=norm(vec(*rd.T)-vec(part.ra,part.dec))*AS
        x.loc[part.index,'missing']=offset
        x.loc[part.index,'major']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    print(x[['source','day','H','residual','missing','major']].round(3).to_string(index=False),flush=True)
    if save:
        x.to_csv(inc/'qf-solution.csv',index=False)
        out=dict(rms=g.rms,epoch=g.epoch,**dict(zip(cols,g.state)),**e)
        pd.DataFrame([out]).to_csv(inc/'qf-state.csv',index=False)
        np.savetxt(inc/'qf-cov.csv',g.cov,delimiter=',')
    return g
if __name__=='__main__':
    if '--local' in sys.argv:
        t=observations()
        t.to_csv(inc/'qf.csv',index=False)
        g=test(t,True)
        if g.rms<.4:print(intersections(g.state,g.epoch).head(12),flush=True)
    else:test(pd.read_csv(available/'qf.csv'))
