"""Check for existing positions within one opposition of a recovered DAD arc."""
from dad_patch import *
from dad_profile import profile
from sky import rows,basis,stations,elements
from known import Catalog
from orbit import Fit
from ztf_extra import cols


def measured(name,threshold=1.5):
    d=sample()
    d=d[d.movid==name].copy()
    d['id']=d.movid+'-'+d.expid.astype(str)
    d['band']='VR'
    tab=[d]
    for p in sorted((base/'patch'/name).glob('day-*.csv')):
        x=pd.read_csv(p)
        if not len(x):continue
        x=x[(x.dist<threshold)&(abs(x.mag_auto-d.mag.median())<1.25)&(x['flags']<=3)&(x.magerr_auto<.28)].copy()
        x=x.rename(columns={'mag_auto':'mag','measid':'id','filter':'band'})
        tab.append(x)
    return pd.concat([a[['id','mjd','ra','dec','mag','band']] for a in tab],ignore_index=True).sort_values('mjd').reset_index(drop=True)


def report(name):
    d=measured(name)
    w=base/'patch'/name
    print(name,len(d),'visits',len(d.mjd.unique()),flush=True)
    print(d.round(6).to_string(index=False),flush=True)
    if d.mjd.nunique()!=len(d):
        print('Several objects in the same exposure. Resolve alternatives before fitting.')
        return
    h=profile(d)
    print('profile',pd.Series(h).round(5).to_dict(),flush=True)
    if not h:return
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.15,epoch=h['epoch']).solve(np.array([h[k] for k in cols]))
    print('free',round(f.rms,4),{k:round(float(v),4) for k,v in elements(f.state).items()},flush=True)
    arc,z=grid(d,n=1000,radial=41)
    print('grid states',len(z),flush=True)
    if not len(z):return
    x=rows()
    keep=(abs(x['mjd']-arc.epoch)<125)&(abs(x['dec']-d.dec.mean())<7)&(abs(x['ra']-d.ra.mean())<10)
    a=x[keep]
    a=a[np.isin(a['code'],list(stations()))]
    allrows=[]
    for name0,t,site,r,b,mag in [(a['name'],a['mjd'],a['code'],a['ra'],a['dec'],a['mag'])]:
        for day in np.unique(t.astype(int)):
            use=(t.astype(int)==day)
            q=t[use]
            mid=np.array([np.median(q)])
            p=predict(z,tdb(mid)-arc.epoch,observer(mid,'500'))[0][:,0]
            pos=vec(r[use],b[use])
            sep,k=cKDTree(p).query(pos)
            for j in np.flatnonzero(sep*AS<100):
                target=q[j:j+1]
                v=predict(z,tdb(target)-arc.epoch,observer(target,site[use][j:j+1]))[0][:,0]
                e=AS*norm(v-pos[j])
                if min(e)<4:
                    item=dict(name=name0[use][j].decode().strip(),code=site[use][j].decode(),mjd=q[j],ra=r[use][j],dec=b[use][j],mag=mag[use][j],sep=e.min())
                    allrows.append(item)
    print('ITF same season',len(allrows),flush=True)
    if allrows:
        a=pd.DataFrame(allrows)
        a.to_csv(w/'itf.csv',index=False)
        print(a.head(15).round(5).to_string(index=False))
    print('catalog',Catalog().near(d.mjd.iloc[0],'W84',d.ra.iloc[0],d.dec.iloc[0],3),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',nargs='?',default='G5sJ2Bj')
    report(p.parse_args().name)
