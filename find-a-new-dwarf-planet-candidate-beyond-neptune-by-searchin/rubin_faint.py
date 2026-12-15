"""Profile the remaining December trail against a second night and earlier sightlines."""
from rubin_followdec import *
from season_fifth import predict
from sky import rows,stations,tdb
from rubin_december import measure

def dataset(live=False):
    if live:
        x=get_full(5)
        q=x[x.oid.isin([171312760873812093,171317161760391216])]
        q.to_csv(saved/'dec-faint.csv',index=False)
    return pd.read_csv(saved/'dec-faint.csv')

def states(d):
    a=arc(d)
    a.sig[:]=.14
    z=np.geomspace(27.,105.,1200)
    vz=np.linspace(-.995,.995,27)[:,None]*np.sqrt(2*SYSTEM/z)
    st,l,rms=a.profile(z,vz)
    keep=negative(st)&(l<min(l[negative(st)])+13)
    z=norm(st[keep,:3])
    print('sites',len(d),'states',len(z),'range',min(z),max(z),'rms',min(rms[keep]),flush=True)
    return a,st[keep]

def earlier(a,st):
    x=rows()
    keep=(x['mjd']>53500)&(x['mjd']<61390)&(x['ra']>84)&(x['ra']<188)&(x['dec']>-32)&(x['dec']<31)
    y=x[keep]
    y=y[(y['mag']>21.8)|(~np.isfinite(y['mag']))|(y['mag']==0)]
    y=y[np.isin(y['code'],list(stations()))]
    print('ITF eligible',len(y),flush=True)
    days=y['mjd'].astype(int)
    dates=np.unique(days)
    o=observer(dates+.5,'500')
    u=tdb(dates+.5)
    hits=[]
    order=np.argsort(days)
    parts=np.split(order,np.where(np.diff(days[order]))[0]+1)
    # Coarse motion screen. The range-rate grid is sparse for multi-year
    # extrapolation, so use a generous margin and refine the nearest cells.
    for i,ix in enumerate(parts):
        if i%100==0:
            if (ROOT/'halt').exists() or (area/'stop').exists():return
            print('day',i,len(dates),'near',len(hits),flush=True)
        s=st[::19]
        p=predict(s,u[i:i+1]-a.epoch,o[i:i+1])[0][:,0]
        sub=y[ix]
        gap,k=cKDTree(p).query(vec(sub['ra'],sub['dec']))
        for r in sub[gap*AS<480.]:
            t=np.array([r['mjd']])
            ot=observer(t,r['code'].decode())
            sky=predict(st,tdb(t)-a.epoch,ot)[0][:,0]
            sep=AS*norm(sky-vec(r['ra'],r['dec']))
            j=sep.argmin()
            if sep[j]>120:continue
            hits.append(dict(name=r['name'].decode(),code=r['code'].decode(),mjd=r['mjd'],ra=r['ra'],dec=r['dec'],
                mag=r['mag'],sep=sep[j],r=norm(st[j,:3]),epoch=a.epoch,**dict(zip(cols,st[j]))))
    if hits:
        h=pd.DataFrame(hits).sort_values('sep')
        h.to_csv(area/'possible.csv',index=False)
        print(h.iloc[:12,:8].round(3).to_string(index=False),flush=True)

def gather():
    for ra,dec,r,t in [(149.19,2.73,.365,61032.),(148.71,2.85,.42,61095.),(148.19,2.90,.37,61103.),
                        (148.72,2.65,.34,61023.),(148.11,3.12,.33,61152.)]:
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        print('request',ra,dec,t,flush=True)
        d=query(ra,dec,r,t,700)
        print('rows',len(d),d.utc.astype(int).value_counts().to_dict() if len(d) else '',flush=True)
        if len(d):d.to_csv(area/f'patch-{ra}.csv.gz',index=False)
        time.sleep(40)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--archive',action='store_true')
    p.add_argument('--gather',action='store_true')
    b=p.parse_args()
    if b.gather:gather()
    else:
        d=dataset(b.freeze)
        a,st=states(d)
        if b.archive:earlier(a,st)
