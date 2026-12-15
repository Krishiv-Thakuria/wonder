"""Give each possible extra night a turn at constraining the bulge orbit."""
from decam_corridor import *
from season_fifth import refine
from ztf_extra import offsets
from orbit import Gravity
def trials():
    x=group()
    y=pd.read_csv(target/'close.csv')
    t=tdb(x.mjd.to_numpy())
    o=observer(x.mjd.to_numpy(),'W84')
    v=vec(x.ra,x.dec)
    ts,ix=np.unique(y.mjd.to_numpy(),return_inverse=True)
    obs=observer(ts,'W84')[ix]
    outputs=[]
    for j in range(0,len(y),250):
        if (ROOT/'halt').exists() or (folder/'halt').exists():return
        d=y.iloc[j:j+250].copy()
        n=len(d)
        vectors=np.concatenate([np.tile(v,(n,1,1)),vec(d.ra,d.dec)[:,None,:]],axis=1)
        sites=np.concatenate([np.tile(o,(n,1,1)),obs[j:j+n,None,:]],axis=1)
        times=np.c_[np.tile(t,(n,1)),tdb(d.mjd.to_numpy())]-d.epoch.to_numpy()[:,None]
        s,rms=refine(d[cols].to_numpy(copy=True),times,sites,vectors)
        s,rms2=refine(s,times,sites,vectors)
        d[cols]=s
        d['rms']=rms2
        d['dist']=norm(s[:,:3])
        d['rel']=norm(s[:,3:])**2*d.dist/(2*SYSTEM)
        outputs.append(d)
    a=pd.concat(outputs,ignore_index=True)
    print('solutions',len(a),'pass',sum(a.rms<.15),a.rms.describe().to_dict(),flush=True)
    a.to_csv(target/'two-years.csv.gz',index=False)
def test():
    a=pd.read_csv(target/'two-years.csv.gz')
    a=a[(a.rms<.17)&(a.rel<1)].copy()
    a['trial']=a.index
    u=pd.read_csv(target/'window-positions.csv.gz')
    t,j=np.unique(u.mjd.to_numpy(),return_inverse=True)
    o=observer(t,'W84')
    uv=vec(u.ra,u.dec)
    records=[]
    for k,utc in enumerate(t):
        if (ROOT/'halt').exists() or (folder/'halt').exists():return
        ix=np.flatnonzero(j==k)
        z=a[abs(a.mjd-utc)>.55]
        if not len(z):continue
        v=predict(z[cols].values,(tdb(utc)-z.epoch.values)[:,None],o[k:k+1])[0][:,0]
        matches=cKDTree(v).sparse_distance_matrix(cKDTree(uv[ix]),26./AS,output_type='coo_matrix')
        if not matches.nnz:continue
        dx=AS*np.einsum('nij,nj->ni',basis(v[matches.row])[:,:2,:],uv[ix[matches.col]]-v[matches.row])
        dist=norm(dx[:,None,:]-offsets)
        take=dist.min(axis=1)<4.0
        b=u.iloc[ix[matches.col[take]]].copy()
        b['trial']=z.trial.values[matches.row[take]]
        b['control']=dist[take].argmin(axis=1)
        b['sep']=dist[take].min(axis=1)
        b['gapdays']=abs(utc-z.mjd.values[matches.row[take]])
        records.append(b)
    h=pd.concat(records,ignore_index=True)
    h.to_csv(target/'extra.csv',index=False)
    for radius in [.5,1.,2.,4.]:
        q=h[(h.sep<radius)&(abs(h.V-22.8)<1.15)]
        print('radius',radius,q.groupby('control').size().reindex(range(9),fill_value=0).to_list(),flush=True)
    q=h[h.control==0]
    print('predictions',len(q),q.trial.nunique(),sum(q.gapdays>130),flush=True)
    print(q.nsmallest(8,'sep')[['trial','id','mjd','V','gapdays','sep']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':trials();test()
