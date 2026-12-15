"""Screen the two Subaru paths for earlier names and nearby observations."""
from daily_hsc import *
from known import Catalog
from sky import rows
from orbit import Gravity
from proximity import state
def check(a):
    f=model(a,free=True)
    f.g=Gravity(48000.,61500.)
    cat=Catalog(root)
    mid=a.iloc[len(a)//2]
    print('nearest',cat.near(mid.mjd,'T09',mid.ra,mid.dec,5),flush=True)
    print(a.groupby('band').mag.agg(['size','min','median','max']),flush=True)
    print('direct ITF')
    q=intersections(f.state,f.epoch)
    print(q.sort_values('sep').head(8),flush=True)
    # Search older anonymous observations with the propagated covariance.
    r=rows()
    r=r[(r['code']==b'T09')&(abs(r['ra']-150.)<10)&(abs(r['dec']-2.)<7)]
    print('nearby T09',len(r),flush=True)
    t,ix=np.unique(r['mjd'],return_inverse=True)
    pos,c,_=f.predict(t,'T09')
    p=vec(*pos.T)
    xy=AS*np.einsum('nij,nj->ni',basis(p)[:,:2][ix],vec(r['ra'],r['dec'])-p[ix])
    z=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(c+np.eye(2)*.25**2)[ix],xy))
    x=pd.DataFrame(r).assign(sep=norm(xy),sig=np.sqrt(np.linalg.eigvalsh(c)[:,1])[ix],z=z)
    print(x.nsmallest(8,'z').round(3).to_string(index=False))
    x[x.z<10].to_csv(root/('possible-'+a.name.iloc[0]+'.csv'),index=False)
if __name__=='__main__':
    d=source()
    links=pd.read_csv(dest/'fresh-cosmos-hold.csv')
    for label,q in links.groupby('label'):
        check(d[d.name.isin(q.held)])
