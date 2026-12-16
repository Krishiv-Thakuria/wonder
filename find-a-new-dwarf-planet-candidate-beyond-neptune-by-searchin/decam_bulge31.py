"""Resolve all June measurements and repeat the fits with individual astrometry."""
from decam_bulge14 import *
from decam_predict13 import pack
from sky import elements
from orbit import Fit
def individual(folder=path,ex=None):
    raw=pd.read_csv(folder/'measure.csv.gz')
    if ex is None:ex=all_visits()
    a=timed(raw[~raw.objectid.isin(extra)],ex)
    d=a[a.mjd<56500].copy()
    u=a[a.objectid==test_id].copy()
    assert d.measid.nunique()==d.expnum.nunique()==len(d)==31
    assert len(u)==1 and set(d.objectid)==set(base().query('code=="W84"').id)
    return d,u,raw[raw.objectid.isin(extra)].copy()
def solve31(d,u,use2014=False,weight='equal'):
    v=pd.read_csv(pack/'centroids.csv')
    v=v[v.day.isin([56474,56486,56488])].copy()
    w=pd.concat([d,u],ignore_index=True) if use2014 else d.copy()
    n=w.groupby(w.mjd.astype(int)).mjd.transform('size').to_numpy()
    uncertainty=(.10 if weight=='equal' else np.clip(np.hypot(w.raerr,w.decerr)/np.sqrt(2.),.075,.34))
    w['error']=np.sqrt(uncertainty**2+.035**2*n)
    b=pd.concat([w.assign(code='W84'),v.assign(error=.16)],ignore_index=True).sort_values('mjd')
    model=solution('long' if use2014 else 'short')
    f=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,b.error,epoch=model.epoch,limits=(54800.,61650.)).solve(model.state)
    e=elements(f.state)
    t=np.array([56417.33337700533,u.mjd.iat[0],56814.27,56839.15])
    z,c,_=f.predict(t,'W84')
    off=AS*norm(vec(*z[1])-vec(u.ra.iat[0],u.dec.iat[0]))
    print('2014',use2014,weight,len(b),'rms r q H 2014 err',np.round([f.rms,e['r'],e['q'],d.V.median()-10*np.log10(e['r']),off],4),flush=True)
    print('May and 2014',np.c_[z[:2],np.sqrt(np.linalg.eigvalsh(c)[:2,1])].round(6))
    resid=b[['mjd','code','ra','dec','error']].copy()
    resid['east'],resid['north']=f.res.T
    return f,resid
if __name__=='__main__':
    d,u,stars=individual()
    for x in [False,True]:
        for weight in ['equal','formal']:solve31(d,u,x,weight)
