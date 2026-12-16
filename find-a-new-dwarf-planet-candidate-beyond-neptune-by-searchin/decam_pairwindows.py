"""Search other nights of the DECam exposure log for each compatible pair."""
from decam_angulargraph import points,work,profile,all_visits
from canfind_span import corridor,prior
from canfind_profile import *
def footprint(x,s,ex):
    mid=ex.mjd.to_numpy()+ex.exptime.to_numpy()/172800.
    lo,hi=corridor(s,mid.min(),mid.max())
    vr=vec(ex.ra,ex.dec)
    # Extra margin for interpolation and topocentric effects in coarse filtering.
    night=(mid-.6).astype(int)
    ok=~np.isin(night,(x.mjd-.6).astype(int))
    ok &= (vr>lo(mid)-1.39*np.pi/180).all(axis=1)&(vr<hi(mid)+1.39*np.pi/180).all(axis=1)
    y=ex.loc[ok].copy()
    if not len(y):return y
    y['mid']=mid[ok]
    y['night']=night[ok]
    y['limitV']=y.depth95+y['filter'].str.lower().map({'g':-.43,'r':.3,'i':.54,'z':.68,'vr':.1})
    obs=observer(mid[ok],'W84')
    u=predict(s[statecols].to_numpy(),tdb(mid[ok])-s.epoch.iloc[0],obs)[0]
    gap=AS*norm(u-vr[ok])/3600.
    y['frac']=(gap<1.08).mean(axis=0)
    y['minimum']=gap.min(axis=0)
    y['pra'],y['pdec']=lonlat(unit(u.mean(axis=0)))
    y['envelope']=AS*norm(u-unit(u.mean(axis=0))).max(axis=0)
    return y[y.minimum<1.15].copy()

def solve(i,choices,history=True):
    ex=all_visits()
    w=work/str(i)
    z=points(w,ex)
    d=pd.read_csv(w/'checks.csv')
    for j in choices:
        if (ROOT/'halt').exists():return
        row=d.iloc[j]
        p=w/('pair-'+str(j))
        p.mkdir(exist_ok=True)
        x=z[z.objectid.isin([row['first'],row.second])].sort_values('mjd')
        x.to_csv(p/'motion.csv',index=False)
        v=profile(x,nr=1180,nv=43)
        if not len(v):continue
        v=v[v.delta<9]
        s=v.iloc[np.linspace(0,len(v)-1,min(1050,len(v)),dtype=int)]
        s.to_csv(p/'family.csv',index=False)
        print('field',i,'pair',j,'size',len(x),'sample',len(s),'range',np.round([v.r.min(),v.r.max(),v.H.min(),v.H.max()],3),flush=True)
        y=footprint(x,s,ex)
        y.to_csv(p/'visits.csv',index=False)
        if len(y):
            print(y.groupby('night').agg({'expnum':'size','limitV':'max','frac':'max','envelope':'max'}).head(42).round(3).to_string(),flush=True)
        if history and not (p/'itf.csv').exists():
            prior(s).to_csv(p/'itf.csv',index=False)
if __name__=='__main__':solve(1053,[0,3,2,1,4])
