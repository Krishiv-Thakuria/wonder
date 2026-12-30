"""Re-score Price et al. event lists at confirmed planet hosts for an inertial transmitter."""
import re
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, EarthLocation
from astropy import units as u
from astropy.utils import iers
from radio_orbit import LIGHT,FIG,CACHE,OUT,fetch

iers.conf.auto_download=False
API='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
QUERY='select hostname,hip_name,pl_name,pl_orbper,pl_rade,pl_bmasse,sy_dist,ra,dec from pscomppars where hip_name is not null'
BANDS=['lband','sband','pks10cm']
URL='https://seti.berkeley.edu/listen2019/'
GBT=EarthLocation.from_geodetic(-79.83984,38.43313,824)
PKS=EarthLocation.from_geodetic(148.26351,-32.99840,415)


def hosts():
    query=fetch(CACHE/'hosts.csv',API,params={'query':QUERY,'format':'csv'})
    h=pd.read_csv(query)
    # HIP IDs resolve only unambiguous, direct identifier matches.
    h=h[h.groupby('hip_name').hostname.transform('nunique')==1].copy()
    h['hip']=h.hip_name.str.extract(r'^HIP (\d+)$')[0]
    h=h.dropna(subset=['hip','ra','dec'])
    h['planets']=h.groupby('hip').pl_name.transform('nunique')
    h=h.sort_values('pl_name').drop_duplicates('hip')
    return h[['hip','hostname','planets','ra','dec','sy_dist']]


def events():
    events=[]
    for band in BANDS:
        p=fetch(CACHE/(band+'.csv'),URL+band+'2019_events.csv',interval=1)
        d=pd.read_csv(p)
        for j,row in enumerate(d.itertuples()):
            a=re.fullmatch(r'HIP(\d+)(?:_S)?',row.Source)
            t=re.search(r'guppi_(\d{5})_(\d{5})_',row.FileID)
            ts=float(t[1])+float(t[2])/86400 if t else np.nan
            v=[np.fromstring(k.strip()[1:-1],sep=' ') for k in (row.Freqs,row.DriftRates,row.SNR)]
            assert all(len(k)==row.Nevent for k in v)
            for i,(mhz,drift,snr) in enumerate(zip(*v)):
                events.append((band,j,i,row.Source,a[1] if a else '',row.FileID,ts,mhz,drift,snr))
    events=pd.DataFrame(events,columns=['band','group','member','source','hip','file','mjd','mhz','drift','snr'])
    events['field']=events.source.str.replace('_S$','',regex=True)
    return events


def velocity(tab,seconds):
    # Project barycentric velocity towards the source. In the nonrelativistic
    # approximation a positive projection increases received frequency.
    t=Time(tab.mjd.to_numpy()+seconds/86400,format='mjd',scale='utc')
    xyz=get_body_barycentric_posvel('earth',t)[1].xyz.to_value(u.m/u.s)
    for mask,site in ((tab.band!='pks10cm',GBT),(tab.band=='pks10cm',PKS)):
        if mask.any():
            k=mask.to_numpy()
            xyz[:,k]+=site.get_gcrs_posvel(t[k])[1].xyz.to_value(u.m/u.s)
    ra,dec=np.deg2rad(tab[['ra','dec']].to_numpy()).T
    unit=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
    return (xyz*unit).sum(axis=0)


def controls(d,a):
    # The nearest other field in the same observing band is a check on
    # persistent carriers. It is not equivalent to raw off-source spectra.
    values=[]
    for band,e in a.groupby('band'):
        v=d[d.band==band].sort_values('mhz')
        x=v.mhz.to_numpy()*1.e6
        lab=v.field.to_numpy()
        centers=e.mhz.to_numpy()*1.e6
        l=np.searchsorted(x,centers-125000)
        h=np.searchsorted(x,centers+125000,'right')
        for r,k,j in zip(e.itertuples(),l,h):
            skip=lab[k:j]!=r.field
            q=np.unique(lab[k:j][skip])
            delta=abs(x[k:j][skip]-r.mhz*1.e6)
            values.append((r.Index,len(q),delta.min() if len(delta) else np.nan))
    matches=pd.DataFrame(values,columns=['index','fields125k','nearest_hz']).set_index('index')
    return a.join(matches)


def main():
    d=events()
    z=d.merge(hosts(),on='hip',how='inner')
    print('total groups',d.groupby(['band','group']).ngroups,'events',len(d))
    print('host groups',z.groupby(['band','group']).ngroups,'events',len(z),'hosts',z.hip.nunique())
    print('missing times',z[z.mjd.isna()][['source','hostname','mhz']].to_string(index=False))
    tab=z.dropna(subset=['mjd']).drop_duplicates('file').reset_index(drop=True)
    tab['v']=velocity(tab,0.)
    tab['acc']=(velocity(tab,300.)-tab.v)/300
    tab['acc_late']=(velocity(tab,1500.)-velocity(tab,1200.))/300
    ix=tab.set_index('file')
    z=controls(d,z)
    z['predicted']=z.file.map(ix.acc)*z.mhz*1.e6/LIGHT
    z['pred_late']=z.file.map(ix.acc_late)*z.mhz*1.e6/LIGHT
    z['bary_hz']=z.mhz*1.e6/(1+z.file.map(ix.v)/LIGHT)
    z['diff']=z.drift-z.predicted
    z['motion']=abs(z['diff'])<=.010
    z['solo']=z.fields125k==0
    z['quiet']=z.nearest_hz.isna()|(z.nearest_hz>600)
    z['both']=z.solo&z.motion
    z['late_motion']=abs(z.pred_late-z.drift)<=.01
    print(z.groupby('band')[['motion','quiet','solo','both','late_motion']].sum())
    print('quiet motion',len(z[z.quiet&z.motion]),'hosts',z[z.motion].hip.nunique())
    print(z[z.both][['hostname','source','mhz','drift','snr','predicted','pred_late']].round(6).to_string(index=False)[:900])
    print('file count',len(tab),'unique hosts',tab.hip.nunique())
    print('repeat hosts',tab.groupby(['hip','band']).size().value_counts())
    z.to_csv(FIG/'planet_hosts.csv',index=False,float_format='%.14g')
    tab.to_csv(OUT/'host_visits.csv',index=False)
    return z,tab


if __name__=='__main__':main()
