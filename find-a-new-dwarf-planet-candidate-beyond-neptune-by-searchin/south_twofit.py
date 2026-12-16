"""Use measured astrometry to predict and refit the fourth-night matches."""
from south_twodata import *
from orbit import Fit,Gravity
from sky import elements
from scipy.stats import chi2
statecols=['x','y','z','vx','vy','vz']

def hit_data(p=base,live=True):
    h=pd.read_csv(p/'hits.csv')
    h=h[h.control==0].copy()
    d=h[['id']].drop_duplicates().assign(ndet=1)
    w=p/'held'
    if live:
        if stop():return
        w.mkdir(exist_ok=True)
        z=measure(d,w)
        if z is None:return
    else:z=pd.read_csv(w/'measure.csv.gz')
    assert set(z.objectid)==set(h.id)
    return z,h

def other(z,ex):
    m=timed(z,ex)
    m['ratio']=m.fwhm/ex.set_index('exposure').fwhm.loc[m.exposure].to_numpy()
    return m.assign(id=m.objectid,code='W84',sigma=m.sig)

def solve(x,y,g):
    f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sigma,epoch=y.epoch)
    f.g=g
    f.solve(y[statecols].to_numpy(float))
    el=elements(f.state)
    data=dict(epoch=f.epoch,**dict(zip(statecols,f.state)),**el,n=len(x),chi=f.chi2,
              p=chi2.sf(f.chi2,2*len(x)-6),maxerr=max(norm(f.res)),rms=f.rms,
              spread=np.ptp(x.V.to_numpy()),H=x.V.median()-5*np.log10(el['r']*norm(f.state[:3]-f.obs).mean()),
              shape=x.ratio.between(.5,1.75).mean(),flags=x['flags'].max())
    return f,data

def check(a,d,h,z,limit=False):
    g=Gravity(55000.,61600.)
    records=[];extra=[]
    groups={k:v for k,v in d.groupby('id')}
    linked={(i,j):b for (i,j),b in h.groupby(['tile','trial'])}
    missing=0
    for _,r in a.iterrows():
        if stop():break
        key=(r.tile,r.trial)
        if limit and key not in linked:continue
        if not all(v in groups for v in r.ids.split()):
            missing+=1
            continue
        x=pd.concat([groups[v] for v in r.ids.split()],ignore_index=True).sort_values('mjd')
        assert x.expnum.is_unique
        f,c=solve(x,r,g)
        rows=dict(tile=r.tile,trial=r.trial,ids=r.ids,**c)
        records.append(rows)
        if len(records)%100==0:print('fit',len(records),'missing',missing,'possible',sum(b['p']>.01 and b['q']>15 and b['e']<1 for b in records),flush=True)
        if key not in linked:continue
        for b in linked[key].itertuples():
            y=z[z.id==b.id].copy()
            assert len(y)==1 and abs(y.mjd.item()-b.mjd)<.001
            u,cov,_=f.predict(y.mjd,'W84')
            err=AS*norm(vec(y.ra,y.dec)-vec(*u.T)).item()
            formal=np.sqrt(np.linalg.eigvalsh(cov)[0,1])
            v=pd.concat([x,y],ignore_index=True).sort_values('mjd')
            joint,j=solve(v,pd.Series(rows),g)
            extra.append(dict(tile=r.tile,trial=r.trial,ids=r.ids,id=b.id,sep=b.sep,err=err,formal=formal,
                  scaled=err/np.hypot(formal,y.sigma.item()),initial=c['p'],dV=y.V.item()-x.V.median(),**j))
    return pd.DataFrame(records),pd.DataFrame(extra),missing

def report(q,u,n):
    print('resolved',len(q),'missing',n,'fourth tests',len(u),flush=True)
    for name,t in [('three',q),('four',u)]:
        if not len(t):continue
        a=t[(t.p>.01)&(t.q>15)&(t.e<1)&(t.H<6.2)]
        b=a[(a.spread<1.4)&(a['shape']>.75)]
        print(name,len(a),'also shape and brightness',len(b),flush=True)
    if len(u):print(u.nlargest(6,'p')[['tile','trial','id','err','formal','initial','p','rms','H','q','spread','shape']].round(4).to_string(index=False),flush=True)

def run():
    a,q=gather()
    ex=all_visits()
    d=points(q,ex)
    d.to_csv(base/'points.csv.gz',index=False)
    z,h=hit_data()
    t=other(z,ex)
    r,u,n=check(a,d,h,t)
    report(r,u,n)
    if stop():return
    r.to_csv(base/'refit.csv.gz',index=False)
    u.to_csv(base/'held.csv',index=False)
if __name__=='__main__':run()
