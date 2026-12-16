"""Check motion on nearby February/March 2016 or later DECam dates in the narrow strips."""
from decam_junetube import *
from decam_junelong import search
def get():
    d=pd.read_csv(folder/'all_visits.csv')
    u=pd.concat([pd.read_csv(f) for f in home.glob('*.csv.gz')],ignore_index=True).drop_duplicates('measid')
    u=timed(u[u.exposure.isin(d.exposure)],d)
    print('strip',len(u),'epochs',u.expnum.nunique(),flush=True)
    u=u[u.V.between(21.43,24.21)&(u.fwhm>.4)&(u.fwhm<2.8)&(u['flags']<5)].copy()
    u['id']=u.measid
    u['code']='W84'
    return u.reset_index(drop=True)

def link():
    x,t,old,epoch=inputs()
    d=get()
    e=pd.read_csv(p/'constrained.csv')
    q=search(x,e[e.delta<14],d)
    if not len(q):return
    q.to_csv(p/'slit-test.csv',index=False)
    c=pd.read_csv(p/'all_visits.csv').set_index('expnum')
    print('matches',len(q),'new',sum(~q.objectid.isin(old.objectid)))
    a=q[~q.objectid.isin(old.objectid)&(q.loss<.235)].copy()
    a['ratio']=a.fwhm/c.loc[a.expnum].fwhm.to_numpy()
    a['H']=x.V.median()-10*np.log10(norm(a[statecols].to_numpy()[:,:3]))
    print(a[['objectid','expnum','flags','V','loss','H','ratio']].head(12).round(3).to_string(index=False))
    times,ix=np.unique(d.mjd.to_numpy(),return_inverse=True)
    pos=vec(d.ra,d.dec)
    u=predict(q[statecols].to_numpy(),tdb(times)-epoch,observer(times,'W84'))[0]
    j=np.searchsorted(times,q.mjd.to_numpy())
    start=vec(q.ra,q.dec)
    rows=[]
    for k,day in enumerate(times):
        ii=np.flatnonzero(ix==k)
        delta=day-q.mjd.to_numpy()
        pred=u[:,k]-u[np.arange(len(q)),j]+start
        gap,v=cKDTree(pos[ii]).query(pred)
        for i in np.flatnonzero((abs(delta)>.001)&(abs(delta)<4.5)&(gap*AS<2.4)):
            r=q.iloc[i]
            h=d.iloc[ii[v[i]]]
            rows.append(dict(seed=r.measid,id1=r.objectid,other=h.measid,id2=h.objectid,dt=delta[i],e1=r.expnum,e2=h.expnum,
                gap=gap[i]*AS,V1=r.V,V2=h.V,loss=r.loss))
    if rows:
        a=pd.DataFrame(rows).sort_values('gap')
        a.to_csv(p/'slit-pairs.csv',index=False)
        print(a.drop(columns=['seed','other']).head(9).round(4).to_string(index=False))
if __name__=='__main__':link()
