"""Re-open later NSC visits using the complete R209 forecast covariance."""
from decam_predict13 import *
from sky import dot
def sources():
    u=pd.read_csv(saved/'strip.csv')
    u=u[(u.rmag>20.9)&(u.rmag<24.0)].copy()
    u['V']=u.rmag+.30
    u['mjd']=u.mid
    with np.load(saved/'visits.npz') as d:
        a=pd.DataFrame({k:d[k].astype(str) if k=='id' else d[k] for k in d.files})
    return pd.concat([u[a.columns.drop('expnum')],a],ignore_index=True)
def base():
    d=verify()[['id','mjd','ra','dec','V']].copy().assign(code='W84')
    a=pd.read_csv(pack/'centroids.csv')
    a=a[a.day.isin([56474,56486,56488])].copy()
    a['id']=['ps1-'+str(k) for k in a.day]
    return pd.concat([d,a[['id','mjd','ra','dec','code']]],ignore_index=True)
def near(g,u,limit=4.6):
    t,ix=np.unique(u.mjd.to_numpy(),return_inverse=True)
    rd,cov,_=g.predict(t,'W84')
    rays=vec(*rd.T)
    dv=vec(u.ra,u.dec)-rays[ix]
    m=np.flatnonzero((norm(dv)*AS<np.sqrt(np.linalg.eigvalsh(cov[ix])[:,1])*limit+2)&(norm(dv)<.07))
    components=AS*np.einsum('nij,nj->ni',basis(rays[ix[m]])[:,:2,:],dv[m])
    w=cov[ix[m]]+np.eye(2)*.22**2
    stat=np.sqrt(np.einsum('ij,ijk,ik->i',components,np.linalg.inv(w),components))
    z=u.iloc[m].copy()
    z['sig']=stat
    z['sep']=norm(components)
    z['minor'],z['major']=np.sqrt(np.linalg.eigvalsh(w)).T
    z['dx'],z['dy']=components.T
    return z[z.sig<limit].sort_values('sig')
def correct2(d,s,e):
    n=d.groupby(d.mjd.astype(int)).mjd.transform('size').to_numpy()
    sig=np.where(d.code=='F51',.16,np.sqrt(.10**2+.035**2*n))
    sig[d.mjd.to_numpy()>56600]=.175
    return Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,sig,epoch=e,limits=(54800,61700)).solve(s)
def add(d,u):
    return pd.concat([d,u[['id','mjd','ra','dec','V']].assign(code='W84')],ignore_index=True)
def run_scan(start=0,stop=None,tag=""):
    g=solution('short')
    d=base()
    g0=correct2(d,g.state,g.epoch).chi2
    where.mkdir(exist_ok=True,parents=True)
    a=sources()
    b=near(g,a)
    print('total',len(a),'inside',len(b),'within two',sum(b.sig<2),'2014',sum(b.mjd<57000),flush=True)
    print(b.head(9)[['id','mjd','V','sig','sep','major','minor']].round(3).to_string(index=False),flush=True)
    b.to_csv(where/'linked.csv',index=False)
    a=a[abs(a.V-22.8)<.95]
    rows=[];matches=[]
    mask=b[b.sig<3.8].copy()
    print('fitting',len(mask),flush=True)
    mask=mask.iloc[start:stop]
    t,ix=np.unique(a.mjd,return_inverse=True)
    sky=vec(a.ra,a.dec)
    trees=[]
    for k in range(len(t)):
        index=np.flatnonzero(ix==k)
        trees.append((index,cKDTree(sky[index])))
    for i,r in mask.iterrows():
        if (ROOT/'halt').exists() or (where/'stop').exists():return
        q=add(d,b.loc[[i]])
        f=correct2(q,g.state,g.epoch)
        el=elements(f.state)
        if el['e']>1. or f.rms>.16:continue
        rd,cov,_=f.predict(t,'W84')
        v=vec(*rd.T)
        best=np.inf
        for k,(ids,tree) in enumerate(trees):
            if abs(t[k]-r.mjd)<1.:continue
            eig=np.sqrt(np.linalg.eigvalsh(cov[k])+.175**2)
            sel=ids[tree.query_ball_point(v[k],min(5*eig[1],3000)/AS)]
            if not len(sel):continue
            dx=AS*(sky[sel]-v[k])@basis(v[k])[:2].T
            inv=np.linalg.inv(cov[k]+np.eye(2)*.175**2)
            z=np.sqrt(np.einsum('ij,ij->i',dx@inv,dx))
            for j in np.flatnonzero(z<4.):
                h=a.iloc[sel[j]]
                matches.append(dict(first=r.id,other=h.id,one=r.mjd,two=h.mjd,V1=r.V,V2=h.V,sig=z[j],sep=norm(dx[j]),major=eig[1],minor=eig[0]))
                best=min(best,z[j])
        rows.append(dict(id=r.id,mjd=r.mjd,delta=f.chi2-g0,score=best,rms=f.rms,**el,**dict(zip(cols,f.state))))
        if len(rows)%20==0:print('refit',len(rows),len(matches),flush=True)
    m=pd.DataFrame(matches)
    print('fits',len(rows),'matches',len(m),flush=True)
    if len(rows):pd.DataFrame(rows).to_csv(where/(tag+'fits.csv'),index=False)
    if len(m):
        m.to_csv(where/(tag+'more.csv'),index=False)
        print(m.nsmallest(12,'sig').round(3).to_string(index=False))
if __name__=='__main__':
    run_scan()
