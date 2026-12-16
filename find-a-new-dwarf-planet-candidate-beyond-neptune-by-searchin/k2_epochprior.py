"""Reverse proximity screen at catalog observation dates for the K2 experiment."""
from k2_identify import *
from sky import DATA,earth,tdb
from season_fifth import predict
from astropy.time import Time
prior=base/'identifications'

def date_rows():
    known=pd.read_csv(prior/'comparison.csv.gz',dtype={'designation':str})
    j=download().dropna(subset=['ma']).reset_index(drop=True)
    m=[line for line in (DATA/'Distant.txt').read_text().splitlines() if len(line)>=103]
    assert known.designation.to_list()==j.pdes.astype(str).to_list()+[l[166:194].strip() or l[:7].strip() for l in m]
    tail=[f'{l[194:198]}-{l[198:200]}-{l[200:202]}' for l in m]
    a=known.assign(date=j.last_obs.to_list()+tail,endpoint='last')
    b=known.iloc[:len(j)].assign(date=j.first_obs.to_list(),endpoint='first')
    x=pd.concat([a,b],ignore_index=True)
    valid=pd.to_datetime(x.date,errors='coerce').notna()
    print('incomplete date',x.loc[~valid,['catalog','designation','endpoint','date']].to_string(index=False),flush=True)
    x=x[valid].reset_index(drop=True)
    x['utc']=Time(x.date.to_numpy(str),format='iso',scale='utc').mjd+.5
    return x
def screen(x,z):
    t=tdb(x.utc.to_numpy())
    y=x[cols].to_numpy()
    o=earth(t)
    known=predict(y,(t-x.epoch.to_numpy())[:,None],o[:,None,:])[0][:,0]
    days,inv=np.unique(t,return_inverse=True)
    out=np.empty(len(t))
    index=np.empty(len(t),int)
    states=z[cols].to_numpy()
    for i in range(0,len(days),48):
        if stop():raise SystemExit
        d=days[i:i+48]
        u=predict(states,d[None]-z.epoch.to_numpy()[:,None],earth(d))[0]
        for k in range(len(d)):
            rows=np.flatnonzero(inv==i+k)
            for rows1 in np.array_split(rows,len(rows)//72+1):
                sep=norm(known[rows1,None,:]-u[None,:,k,:])*AS
                out[rows1]=sep.min(axis=1)
                index[rows1]=sep.argmin(axis=1)
        if i%960==0:print('dates',i,len(days),time.ctime(),flush=True)
    assert np.isfinite(out).all()
    r=x[['catalog','designation','date','endpoint','utc','middle']].copy()
    r['ra'],r['dec']=lonlat(known)
    r['sep']=out;r['model']=index
    r['rho']=z.rho.to_numpy()[index]
    r['dt_day']=r.utc-57566.536
    r['relative']=r.sep/(120.+abs(r.dt_day))
    return r

def run():
    x=date_rows()
    z=pd.read_csv(lead/'family.csv.gz')
    print('directions',len(x),'models',len(z),flush=True)
    r=screen(x,z)
    r.to_csv(prior/'near-days.csv.gz',index=False)
    show=['designation','date','ra','dec','sep','model','rho','relative']
    for k in ['sep','relative']:
        print(r.nsmallest(14,k)[show].round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
