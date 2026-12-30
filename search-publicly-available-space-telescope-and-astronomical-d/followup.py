"""Withhold whole TESS visits, then make a practical table of eclipse times."""
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy import units as u
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.constants import c
from astropy.utils import iers
from scipy.optimize import brentq
from controls import RESULT

iers.conf.auto_download=False
FIELDS={
    44691315:(872529354,146.2674,-39.49157),
    22868360:(22868366,108.94096,-38.86276)
}


def utc_times(bjd,ra,dec):
    direction=SkyCoord(ra,dec,unit='deg').cartesian.xyz.value
    arrival=Time(bjd,format='jd',scale='tdb')
    def delay(t):
        projected=direction@get_body_barycentric('earth',t).xyz.to_value(u.m)
        return projected/c.to_value(u.m/u.s)*u.s
    guess=arrival
    for _ in range(4):
        guess=arrival-delay(guess)
    assert np.max(np.abs((guess+delay(guess)-arrival).sec))<.0001
    return (guess.utc+30*u.s).strftime('%Y-%m-%d %H:%M')


def fit(d,is_long):
    X=np.column_stack([np.ones(len(d)),d.cycle,-d.secondary])[:,:3 if is_long else 2]
    w=d.sigma.to_numpy()**-2
    # Work relative to the mean date for numerical stability.
    m=d.center.mean()
    v=np.linalg.solve((X.T*w)@X,(X.T*w)@(d.center.to_numpy()-m))
    v[0]+=m
    return v


def predict(q,b):
    return b[0]+q.cycle*b[1]-(q.secondary*b[2] if len(b)==3 else 0.)


def limit(frac):
    return brentq(lambda e:(np.arccos(e)-e*np.sqrt(1-e*e))/np.pi-frac,0,1)


def run():
    times=pd.read_csv(RESULT/'eclipse_times.csv')
    forecasts=pd.read_csv(RESULT/'forecasts.csv')
    rows=[]
    frames=[]
    for host,(aperture,ra,dec) in FIELDS.items():
        d=times[(times.aperture==aperture)&times.used].copy()
        is_long=bool(d.secondary.sum())
        q=forecasts[forecasts.host==host].copy()
        q['secondary']=(q.event=='secondary').astype(int)
        b=fit(d,is_long)
        q['time']=predict(q,b)
        assert np.max(abs(q.BJD_TDB-2457000-q.time))*86400<.01
        forecasts_loo=[]
        for sec in sorted(d.sector.unique()):
            test=d[d.sector==sec]
            pars=fit(d[d.sector!=sec],is_long)
            residual=(test.center-predict(test,pars))*1440
            forecasts_loo.append(predict(q,pars).to_numpy())
            for i,r in test.iterrows():
                rows.append(dict(host=host,excluded_sector=sec,cycle=r.cycle,
                   secondary=r.secondary,center_btjd=r.center,miss_min=residual[i],
                   period=pars[1],edge_min=limit(pars[2]/pars[1]) if is_long else np.nan))
        t=q.time.to_numpy()
        q['max_shift_min']=np.amax(abs(np.array(forecasts_loo)-t),axis=0)*1440
        q['utc_geocenter']=utc_times(q.BJD_TDB.to_numpy(),ra,dec)
        q['median_fwhm_h']=q.secondary.map(d.groupby('secondary').hours.median())
        frames.append(q.drop(columns=['time','secondary']))
    checks=pd.DataFrame(rows)
    out=pd.concat(frames).sort_values('BJD_TDB')
    for key,z in checks.groupby(['host','secondary']):
        print(key,len(z),z.excluded_sector.nunique(),'residual min median and max',
              np.round([z.miss_min.abs().median(),z.miss_min.abs().max()],3),
              'period',z.period.min(),z.period.max(),'e limit',z.edge_min.min(),z.edge_min.max())
    print(out.groupby(['host','event']).max_shift_min.max())
    print(out[out.host==44691315].round(3).to_string(index=False))
    print(out.head(2).round(3).to_string(index=False))
    checks.to_csv(RESULT/'held_out.csv',index=False,float_format='%.12g')
    out.to_csv(RESULT/'utc_predictions.csv',index=False,float_format='%.15g')
    return checks,out


if __name__=='__main__':run()
