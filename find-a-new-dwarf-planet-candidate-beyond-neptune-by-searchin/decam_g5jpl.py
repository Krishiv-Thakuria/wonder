"""Compare G5sd1ur with a separate selection of JPL SBDB asteroid solutions."""
from decam_g5four import *
from decam_june1557 import ROOT
from sky import MU,C,DAY0,AU,kernel,EQ2ECL,tdb,unit,observer
from season_fifth import predict
import json,requests,gzip,hashlib
base=folder/'mixed'
fields='pdes,epoch_mjd,a,e,i,om,w,ma,first_obs,last_obs,data_arc,n_obs_used,H,orbit_id'
params={'fields':fields,'full-prec':'true','sb-kind':'a','sb-cdata':'{"AND":["a|GT|18","e|LT|1"]}'}
def download():
    base.mkdir(parents=True,exist_ok=True)
    path=base/'sbdb.json.gz'
    if not path.exists():
        if (ROOT/'halt').exists():raise SystemExit
        r=requests.get('https://ssd-api.jpl.nasa.gov/sbdb_query.api',params=params,timeout=(30,125))
        if r.status_code!=200:print(r.status_code,r.text[:140],flush=True)
        r.raise_for_status()
        d=r.json()
        if d['fields']!=fields.split(',') or len(d['data'])!=int(d['count']):raise ValueError('incomplete query')
        path.write_bytes(gzip.compress(r.content))
    raw=gzip.decompress(path.read_bytes())
    d=json.loads(raw)
    print('SBDB',d['signature'],d['count'],hashlib.sha256(raw).hexdigest(),flush=True)
    return pd.DataFrame(d['data'],columns=d['fields'])

def position(cat):
    t,a,e,i,n,w,m=cat[['epoch_mjd','a','e','i','om','w','ma']].to_numpy(float).T
    i,n,w,m=np.deg2rad([i,n,w,m])
    m=(m+np.pi)%(2*np.pi)-np.pi
    c,s=np.cos,np.sin
    g=np.stack([c(n),s(n),np.zeros(len(i))],axis=1)
    h=np.stack([-s(n)*c(i),c(n)*c(i),s(i)],axis=1)
    P=(g*c(w)[:,None]+h*s(w)[:,None])@EQ2ECL
    Q=(h*c(w)[:,None]-g*s(w)[:,None])@EQ2ECL
    E=m+.85*e*np.sign(m)
    for _ in range(24):E-=(E-e*s(E)-m)/(1.-e*c(E))
    assert np.max(abs(E-e*s(E)-m))<1.e-10
    r=P*(c(E)-e)[:,None]+Q*(np.sqrt(1.-e**2)*s(E))[:,None]
    v=Q*(np.sqrt(1.-e**2)*c(E))[:,None]-P*s(E)[:,None]
    R,V=kernel()[0,10].compute_and_differentiate(DAY0,t)
    return np.c_[a[:,None]*r+R.T/AU,v*(np.sqrt(MU/a)/(1.-e*c(E)))[:,None]+V.T/AU],t
def compare(d,x,f):
    from sky import earth
    from season_fifth import negative
    s,t=position(d)
    u=vec(x.ra,x.dec)
    g=Gravity(36500.,63000.)
    epochs=tdb(x.mjd.to_numpy())
    o=observer(x.mjd.to_numpy(),'W84')
    rank=np.full((len(d),len(u)),np.inf)
    use=negative(s)&(norm(s[:,:3])>9.)
    with np.errstate(invalid='ignore',divide='ignore',over='ignore'):
        z=predict(s[use],epochs[None]-t[use,None],o)[0]
        rank[use]=norm(z-u)*AS
    # Compute nominal directions for the remaining objects directly
    # so near-unbound and inner-perihelion cases also receive a check.
    missing=np.flatnonzero(~np.isfinite(rank).all(axis=1))
    print('also propagate',len(missing),flush=True)
    for j in missing:
        if (ROOT/'halt').exists():return
        q=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=t[j])
        q.g=g
        try:rank[j]=norm(q.evaluate(s[j],epochs,o)[0]-u)*AS
        except (ValueError,ArithmeticError):print('failed',d.pdes.iat[j])
    print('finite',np.isfinite(rank).all(axis=1).sum(),flush=True)
    a=d.copy()
    a['best']=np.min(rank,axis=1)
    a['worst']=np.max(rank,axis=1)
    # Compare each osculating solution to this object's direction at
    # its own epoch as well, so short arcs need not extrapolate to 2015.
    ix=np.flatnonzero((t>49001.)&(t<62500.))
    t0,k=np.unique(t[ix],return_inverse=True)
    obs=earth(t0)
    ref=f.evaluate(f.state,t0,obs)[0]
    delay=norm(s[ix,:3]-obs[k])/C
    q=unit(s[ix,:3]-delay[:,None]*s[ix,3:]-obs[k])
    a['own']=np.inf
    a.loc[ix,'own']=AS*norm(q-ref[k])
    print('linked screen',use.sum(),'own epoch check',len(ix),flush=True)
    for label in ['own','best','worst']:
        print(a.nsmallest(4,label)[['pdes','data_arc','best','worst','own']].round(3).to_string(index=False),flush=True)
    a['rank']=np.minimum(a.best,a.own)
    h=a.nsmallest(40,'rank').copy()
    h=h[(t[h.index]>36500.)&(t[h.index]<62800.)]
    for j,r in h.iterrows():
        if (ROOT/'halt').exists():return
        z=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=t[j])
        z.g=g
        try:y=z.evaluate(s[j],epochs,o)[0]
        except (ValueError,ArithmeticError):continue
        gap=norm(y-u)*AS
        h.loc[j,'min_full']=min(gap)
        h.loc[j,'max_full']=max(gap)
        if 49001.<t[j]<62500.:
            o1=earth(np.array([t[j]]))
            v=z.evaluate(s[j],np.array([t[j]]),o1)[0]
            w=f.evaluate(f.state,np.array([t[j]]),o1)[0]
            h.loc[j,'own_full']=norm(v-w)[0]*AS
    print(h.nsmallest(5,'min_full')[['pdes','data_arc','min_full','max_full','own_full']].round(4).to_string(index=False))
    if '--live' in sys.argv:
        h.to_csv(base/'jpl-close.csv',index=False)
        if '--freeze' in sys.argv:h.to_csv(dest/'jpl-close.csv',index=False)
    return h
def run():
    x,r=data()
    if '--live' not in sys.argv:
        d=pd.read_csv(dest/'jpl-close.csv',dtype={'pdes':str})
        assert len(d)==40
        h=compare(d[fields.split(',')],x,solve(x,r))
        q=h.merge(d,on='pdes',suffixes=('_test','_saved'),validate='one_to_one')
        assert len(q)==40 and np.max(abs(q.min_full_test-q.min_full_saved))<.01
        return h
    d=download()
    print('no mean anomaly',list(d.loc[d.ma.isna(),'pdes']))
    return compare(d.dropna(subset=['ma']).reset_index(drop=True),x,solve(x,r))
if __name__=='__main__':run()
