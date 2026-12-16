"""Look for prior reporting in the local MPC isolated-tracklet archive and other CANFind visits."""
from canfind_known import *
from scipy.spatial import cKDTree
from sky import rows
def history(q):
    d=rows()
    x=q.sort_values('mjd').reset_index(drop=True)
    v=vec(x.ra,x.dec)
    tr=cKDTree(v)
    b=[]
    for k in range(0,len(d),250000):
        y=d[k:k+250000]
        z=y[(y['mjd']>=x.mjd.min()-1)&(y['mjd']<=x.mjd.max()+1)&(y['code']==b'W84')]
        if not len(z):continue
        i,j=np.array([(i,j) for i,js in enumerate(tr.query_ball_point(vec(z['ra'],z['dec']),35./AS)) for j in js],dtype=int).reshape(-1,2).T
        if not len(j):continue
        t=z['mjd'][i]-x.mjd.to_numpy()[j]
        ok=abs(t)<.42
        t,i,j=t[ok],i[ok],j[ok]
        diff=AS*np.einsum('nij,nj->ni',basis(v[j])[:,:2],vec(z['ra'][i],z['dec'][i])-v[j])
        miss=norm(diff-t[:,None]*24*x[['vx','vy']].to_numpy()[j])
        for h in np.flatnonzero(miss<2.):
            r=z[i[h]]
            b.append(dict(id=x.id.iloc[j[h]],name=r['name'].decode(),err=miss[h],mjd=r['mjd'],mag=r['mag'],ra=r['ra'],dec=r['dec']))
    a=pd.DataFrame(b,columns=['id','name','err','mjd','mag','ra','dec'])
    print('ITF',len(a),'tracklets',a.id.nunique(),'names',a.name.nunique(),flush=True)
    if len(a):
        print(a.groupby(['id','name']).err.agg(['size','max']).head(20).round(3).to_string())
    return a
def repeat(q,y):
    tree=cKDTree(vec(y.ra,y.dec))
    out=[]
    for t in q.itertuples():
        a=vec(t.ra,t.dec)
        i=tree.query_ball_point(a,1.45*3600/AS)
        z=y.iloc[i]
        dt=z.mjd.to_numpy()-t.mjd
        xy=AS*(vec(z.ra,z.dec)-a)@basis(a)[:2].T
        v=np.array([t.vx,t.vy])
        dv=norm(z[['vx','vy']].to_numpy()-v)
        sep=norm(xy-v*24*dt[:,None])
        good=(abs(dt)>.6)&(abs(dt)<30.)&(sep<6.+abs(dt)*14.+dt**2)&(dv<1.+.098*abs(dt))&(abs(z.V.to_numpy()-t.V)<1.15)
        for j in np.flatnonzero(good):
            out.append(dict(id=t.id,second=z.id.iloc[j],dt=dt[j],sep=sep[j],dv=dv[j],mag=t.V,lo=t.lo,hi=t.hi))
    a=pd.DataFrame(out)
    print('repeats',len(a),flush=True);print(a.head(20).round(3).to_string(index=False))
    return a
if __name__=='__main__':
    q=pd.read_csv(folder/'nominal.csv')
    y=pd.read_csv(folder/'projected.csv.gz')
    a=q[~(q.sep<3.)]
    repeat(a,y).to_csv(folder/'pairs.csv',index=False)
    history(a).to_csv(folder/'isolated.csv',index=False)
