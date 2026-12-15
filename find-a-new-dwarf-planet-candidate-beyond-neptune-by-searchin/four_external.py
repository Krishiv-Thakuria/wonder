"""Require independent support in the full isolated archive and in other DECam visits."""
from four_asteroids import *
from known import intersections
from ztf_extra import cols
from sky import basis,elements
from orbit import Fit
from north_search import sample,offsets
from scipy.stats import chi2

def fit(d,r):
    return Fit(d.mjd,site,d.ra,d.dec,.14,epoch=r.epoch,limits=(55000.,61500.)).solve(r[cols].to_numpy(float))

def coverage(g,d,q,ref):
    x=q[~q.id.isin(d.id)].copy()
    t,ix=np.unique(x.mjd,return_inverse=True)
    pred,c,_=g.predict(t,site)
    u=vec(*pred.T)
    J=basis(u)[:,:2]
    diff=AS*np.einsum('nij,nj->ni',J[ix],vec(x.ra,x.dec)-u[ix])
    x['sep']=norm(diff)
    x['delta']=abs(x.V-d.V.median())
    W=np.linalg.inv(c+np.eye(2)*.24**2)
    x['z']=np.sqrt(np.einsum('ni,nij,nj->n',diff,W[ix],diff))
    other=x[~x.mjd.astype(int).isin(d.mjd.astype(int))]
    same=x[x.mjd.astype(int).isin(d.mjd.astype(int))]
    near=x[(x.sep<2.)|(x.z<5)]
    print('next',len(other),'min sep',round(other.sep.min(),3),'min z',round(other.z.min(),2),'same-night other',round(same.sep.min(),2),'close',len(near),flush=True)
    if len(near):near.to_csv(outer/(ref+'-extra.csv'),index=False)
    return near
def run():
    ex=all_visits().sort_values('mjd').reset_index(drop=True)
    for tile in [5,2,0,3,1]:
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        w=outer/f'{tile:03d}'
        q=sample(pd.read_csv(ROOT/f'outer/{tile:03d}.csv.gz'),ex)
        r=pd.read_csv(w/'orbits.csv')
        obs=pd.read_csv(w/'positions.csv')
        for k,z in r.iterrows():
            ref=f'{tile:03d}-{k}'
            if (outer/(ref+'-audit.json')).exists():continue
            d=obs[obs.id.isin(z.ids.split())].sort_values('mjd')
            g=fit(d,z)
            print('fit',ref,g.rms,'r',elements(g.state)['r'],flush=True)
            var=np.maximum(d.raerr,d.decerr).values**2+.09**2
            h=Fit(d.mjd,site,d.ra,d.dec,np.sqrt(var),epoch=g.epoch).solve(g.state)
            chi=np.sum(norm(h.res)**2/var)
            p=chi2.sf(chi,2*len(d)-6)
            print('weighted',ref,round(chi,2),p,'largest',max(norm(h.res)),flush=True)
            b=coverage(g,d,q,ref)
            a=intersections(g.state,g.epoch)
            if len(a):a.to_csv(outer/(ref+'-itf.csv'),index=False)
            info=dict(ref=ref,n=len(d),chi=chi,ndof=2*len(d)-6,p=p,closest=len(b),itf=len(a))
            print('audit',info,flush=True)
            (outer/(ref+'-audit.json')).write_text(json.dumps(info))
if __name__=='__main__':run()
