"""Replay the DECam recovery of the object consistent with SkyDex GCT0320."""
from decam_angularbridge import seeds,pairs,vec,AS,norm,statecols,ROOT
from decam_colortest import timed,all_visits
from canfind_profile import profile,observer,predict
from conventions import compare,fetch
from sky import elements,planet,tdb,C,rows
from orbit import Fit
from pathlib import Path
from astropy.time import Time
import pandas as pd,numpy as np
import sys,shutil

source=ROOT/'angular'/'1568'/'full-arc'
packet=Path('measurements/gct0320')
def freeze():
    packet.mkdir(exist_ok=True)
    p=source/'triangle'
    a=pd.read_csv(p/'extended.csv')
    v=all_visits()
    e=v[v.exposure.isin(a.exposure)]
    assert e.exposure.nunique()==len(a)
    e.to_csv(packet/'visits.csv',index=False)
    z=a[pd.read_csv(p/'measure.csv.gz').columns].copy()
    z['mjd']=a.start
    z.to_csv(packet/'positions.csv',index=False)
    b=pd.read_csv(source/'combined'/'objects.csv.gz')
    b[b.id.isin(a.objectid)].to_csv(packet/'other.csv',index=False)
    c=pd.read_csv(fetch('catalog.csv'))
    c[c.id=='GCT0320'].to_csv(packet/'comparison.csv',index=False)
    q=pd.read_csv(p/'itf-control.csv',dtype={'code':str})
    q[['mjd','ra','dec','mag','name','code','band','line','sig']].to_csv(packet/'itf.csv',index=False)
    shutil.copyfile(p/'dr-more.csv',packet/'dr-more.csv')

def prediction(f,d):
    a,c,_=f.predict(d.mjd.to_numpy(),'W84')
    return AS*norm(vec(*a.T)-vec(d.ra,d.dec)),np.sqrt(np.linalg.eigvalsh(c)[:,1])

def replay(path=packet):
    raw=pd.read_csv(path/'positions.csv')
    v=pd.read_csv(path/'visits.csv')
    x=timed(raw,v)
    assert len(x)==23 and x.expnum.is_unique and x.measid.is_unique
    x['year']=pd.to_datetime(x.mjd,unit='D',origin='1858-11-17').dt.year
    origin=x[x.objectid.isin(['125493_6306','125493_7108','125493_7628'])]
    base=x[x.year==2014]
    s=profile(origin,nr=1482,nv=39)
    s=s[s.delta<12]
    more=base[~base.measid.isin(origin.measid)]
    t=more.mjd.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
    dist=AS*norm(u-vec(more.ra,more.dec))
    print('initial',len(origin),'best individual gaps in 2014',dist.min(axis=0))
    assert len(more)==2 and max(dist.min(axis=0))<.3
    q=profile(base,nr=1526,nv=41)
    q=q[q.delta<13]
    r=q.iloc[np.linspace(0,len(q)-1,min(1500,len(q)),dtype=int)]
    d=pd.read_csv(path/'other.csv')
    z=seeds(base,r,d)
    b=pairs(z,r,d,70.)
    print(z[['id','rms','r']].round(6).to_string(index=False))
    print(b.to_string(index=False))
    print('other epochs',len(d),'bridge directions',len(b),flush=True)
    assert set(z.id)==set(d.id) and b.seed.nunique()>=2
    start=z[z.id=='127033_19152'].iloc[0]
    epoch=r.epoch.iat[0]
    def fit(y,initial):
        return Fit(y.mjd,'W84',y.ra,y.dec,y.sig,epoch=epoch,limits=(54500.,62000.)).solve(initial)
    # The initial state and the selection of these rows use no 2019 position.
    train=x[x.year<2019]
    f=fit(train,start[statecols].to_numpy(float))
    a=x[x.year==2019]
    gap,sigma=prediction(f,a)
    print('2019 from 2014 to 2016',gap,sigma)
    assert len(a)==2 and max(gap)<1.08
    joint=fit(x,f.state)
    print('all',len(x),'nights',len(np.unique((x.mjd-.6).astype(int))),'RMS',joint.rms,'max',max(norm(joint.res)))
    print('orbit',elements(joint.state))
    assert joint.rms<.08
    output=[]
    for year,y in x.groupby('year'):
        omit=fit(x[x.year!=year],joint.state)
        err,sig=prediction(omit,y)
        print('omit',year,len(y),max(err),max(sig))
        assert max(err)<{2014:.33,2015:.16,2016:.08,2019:1.08}[year]
        output.extend(dict(measid=m,year=year,miss=h,major=b) for m,h,b in zip(y.measid,err,sig))
    control=pd.read_csv(path/'itf.csv',dtype={'code':str})
    assert (control.code=='W84').all() and (control.name=='G5ro1me').all()
    assert min(abs(control.mjd.to_numpy()[:,None]-x.mjd.to_numpy()).ravel())>.1
    err,sig=prediction(joint,control)
    print('ITF checks',err,sig)
    assert len(control)==4 and max(err)<.18
    c=pd.read_csv(path/'comparison.csv').set_index('id')
    when=Time(c.loc['GCT0320','last_obs']).tdb.mjd
    at=joint.g.integrate(joint.state,epoch,epoch-4,when+3)
    future=at(np.array([when]))[0,:6]
    delta=compare('GCT0320',future,when,c)
    print('at catalog end date',delta)
    assert abs(delta['da'])<.003 and abs(delta['di'])<.001 and abs(delta['de'])<.0003
    assert abs(delta['node_h'])<.002 and abs(delta['peri_h'])<.02
    t=joint.t
    for _ in range(4):
        pos=at(t)[:,:3]
        rho=norm(pos-joint.obs)
        t=joint.t-rho/C
    distance=norm(pos-planet(t,10))
    H=np.median(x.V-5*np.log10(distance*rho))
    print('V proxy with no phase correction',H,'albedo for 400 km',(1329./400.)**2*10**(-.4*H))
    if '--freeze' in sys.argv:
        pd.DataFrame(output).to_csv(packet/'omit.csv',index=False)
        pd.DataFrame([dict(epoch=epoch,**dict(zip(statecols,joint.state)),**elements(joint.state))]).to_csv(packet/'orbit.csv',index=False)
    return joint
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay()
