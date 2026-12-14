"""Fast-motion check for a misleading five-point 71 au path."""
import argparse
import numpy as np,pandas as pd
from sky import AS,vec,norm,basis
from season_images import model
from b1_archive import folder


def close_track(d,anchor):
    # Fit positions relative to the candidate. Score each trial without the anchor.
    row=d[d.id==anchor].iloc[0]
    z=d[(abs(d.mjd-row.mjd)<.10)&(d.ndet==1)].sort_values('mjd').copy()
    v=vec(row.ra,row.dec)
    xy=(vec(z.ra,z.dec)-v)@basis(v)[:2].T*AS
    t=(z.mjd.values-row.mjd)*24.
    active=(abs(t)>.001)
    A=np.column_stack([np.ones(len(t)),t])
    best=(0,None)
    for j in np.flatnonzero(abs(t)>.15):
        speed=xy[j]/t[j]
        if not 6<norm(speed)<100:continue
        error=norm(xy-t[:,None]*speed)
        for tolerance in [.75,.55,.45]:
            take=active&(error<tolerance)
            if sum(take)<3:break
            beta=np.linalg.lstsq(A[take],xy[take],rcond=None)[0]
            error=norm(xy-A@beta)
        take=active&(error<.45)
        if sum(take)>best[0]:best=sum(take),take
    if best[0]<6:
        print(anchor,'no supported fast track')
        return
    take=best[1]
    assert z.mjd[take].is_unique
    beta=np.linalg.lstsq(A[take],xy[take],rcond=None)[0]
    error=norm(xy-A@beta)
    rms=np.mean(error[take]**2)**.5
    print(anchor,'others',sum(take),'span h',np.ptp(t[take]),'speed',norm(beta[1]),
          'vector',beta[1],'rms',rms,'omitted miss',norm(beta[0]),
          'before / after',sum(t[take]<0),sum(t[take]>0))
    z['dt_hours']=t
    z['error']=error
    z['east'],z['north']=xy.T
    z['train']=take
    return z[take|~active]


def check(frozen):
    folder.mkdir(exist_ok=True,parents=True)
    if frozen:
        d=pd.read_csv('measurements/fast69.csv')
        key='107253_22640'
        close_track(d,key)
        from orbit import Fit
        x=pd.read_csv('measurements/slow69.csv')
        f=Fit(x.mjd.values,'W84',x.ra.values,x.dec.values,.2,epoch=x.epoch.iloc[0])
        f.solve(x.iloc[0][['x','y','z','vx','vy','vz']].to_numpy(dtype=float))
        t=x.loc[x.id==key,'mjd'].iloc[0]
        q=f.predict(t+np.array([-.5,.5])/24.,'W84')[0]
        print('apparent orbit',f.rms,'slow arcsec/hour',norm(vec(*q[1])-vec(*q[0]))*AS)
        return
    f,original=model('0069-99-26239')
    for day,target in [(58753,'107253_22640'),(58723,'106741_20688'),(58723,'106741_15289')]:
        d=pd.read_csv(folder/('test69-%d-object.csv.gz'%day))
        z=close_track(d,target)
        if z is None:continue
        r=original[original.id==target].iloc[0]
        p=f.predict(np.array([r.mjd-.5/24.,r.mjd+.5/24.]),'W84')[0]
        print('model arcsec/hour',norm(vec(*p[1])-vec(*p[0]))*AS)
        z.to_csv(folder/('fast-'+target+'.csv'),index=False,float_format='%.10f')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    check(p.parse_args().frozen)
