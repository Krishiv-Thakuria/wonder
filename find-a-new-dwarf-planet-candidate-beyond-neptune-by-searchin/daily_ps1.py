"""Withhold all earlier Pan-STARRS years from a fit to a newly assigned arc."""
from daily_designations import *
from ps1 import footprints
from pan_positions import detections
from astropy.time import Time
def as_utc(obs):
    return Time(np.asarray(obs),format="mjd",scale="tai").utc.mjd
from requests import RequestException
from sky import elements,basis
def base(name):
    tag=name.replace(' ','_')
    home=root/tag
    home.mkdir(exist_ok=True)
    b=pd.read_csv(root/(tag+'-old.csv'))
    s=pd.read_csv(root/'states.csv')
    z=s[s.label==name].iloc[0]
    g=Fit(b.mjd,b.code,b.ra,b.dec,.4,epoch=z.epoch,limits=(54500.,61600.)).solve(z[cols].to_numpy(float))
    print(name,len(b),g.rms,norm(g.res).max(),elements(g.state)['r'],flush=True)
    return home,b,z,g
def gather(name,limit):
    w,b,z,g=base(name)
    a=footprints(g,w)
    a=a[a['filter'].isin(list('griz'))&(a.badflag==0)].sort_values('mjd')
    a=a.assign(day=a.mjd.astype(int))
    print('visits',len(a),'nights',a.day.nunique(),'sigmas',a.sigmax.min(),a.sigmax.max(),flush=True)
    print(a.groupby('filter').day.nunique().to_dict())
    a=a.assign(score=a.sigmax*.08+a['filter'].map(dict(i=.0,r=.1,g=.7,z=.35))-.08*a.groupby('day').mjd.transform('size'))
    errors=0
    for _,r in a.sort_values('score').drop_duplicates('day').head(limit).iterrows():
        if (ROOT/'halt').exists() or (w/'stop').exists():return
        key=w/('ps1-'+str(r.day)+'.csv.gz')
        if key.exists():continue
        t=a[a.day==r.day].mjd.to_numpy()
        v,c,_=g.predict(t,'F51')
        width=AS*norm(vec(*v.T)-vec(r.pred_ra,r.pred_dec)).max()+max(10.,5*r.sigmax)
        angle=max(.0086,min(.027,width/3600.))
        try:
            d=detections(r.pred_ra,r.pred_dec,angle,flux=None)
            d.to_csv(key,index=False)
            report(d,g,t)
            errors=0
        except (RequestException,ValueError) as e:
            print('error',type(e).__name__,str(e)[:90],flush=True)
            errors+=1
            if errors>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(41+errors*50)
def report(d,g,t):
    x=d[abs(d.obsTime-int(t[0])-.5)<.5].copy()
    if not len(x):return
    rd,c,_=g.predict(as_utc(x.obsTime.values),'F51')
    p=vec(*rd.T)
    xy=AS*np.einsum('nij,nj->ni',basis(p)[:,:2],vec(x.ra,x.dec)-p)
    x['miss']=norm(xy)
    x['sig']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    x['z']=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(c+np.eye(2)*.18**2),xy))
    x['mag']=-2.5*np.log10(x.psfFlux.where(x.psfFlux>0)/3631.)
    near=x.nsmallest(2,'z')
    print(int(t[0]),len(x),near[['obsTime','filterID','mag','miss','z','sig','psfQfPerfect']].round(4).values.tolist(),flush=True)
    return x
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name')
    p.add_argument('--limit',default=16,type=int)
    a=p.parse_args()
    gather(a.name,a.limit)
