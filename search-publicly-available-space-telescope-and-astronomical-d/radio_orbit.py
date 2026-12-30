"""Compute site-specific instantaneous Doppler predictions for the labeled Atlas pointings."""
from io import StringIO
from astropy.time import Time
from radio_data import OUT, CACHE, FIG, convert, fetch, MONTHS, np, pd

LIGHT=299792458.
HORIZ='https://ssd.jpl.nasa.gov/api/horizons.api'


def scans(key):
    convert(key)
    t=pd.read_csv(OUT/(key+'.csv'),converters={'tstart':float,'foff':float})
    starts=np.sort(t.tstart.unique())
    visit=np.cumsum(np.r_[1,np.diff(starts)*86400>30])
    t['scan']=np.searchsorted(starts,t.tstart)
    t['scan']=visit[t.scan.to_numpy()]
    t['month']=key
    assert not t.duplicated(['beam','tstart']).any()
    return t


def schedule(t):
    # Group only nearly simultaneous worker timestamps. Do not merge scans
    # or count compute nodes as additional independent encounters.
    q=t[t.beam==0]
    g=q.groupby('scan')
    assert (g.sourceName.nunique()==1).all()
    assert ((g.numTimesteps.max()-g.numTimesteps.min())<=1).all() and (g.foff.nunique()==1).all()
    assert ((g.tstart.max()-g.tstart.min())*86400 < 15).all()
    z=g.agg(source=('sourceName','first'),mjd=('tstart','median'),ra=('ra','first'),dec=('dec','first'),
            dt=('tsamp','first'),bins=('numTimesteps','median'),df=('foff','first'))
    z['duration']=z.dt*z.bins
    z['beams']=t.groupby('scan').beam.nunique()
    z['utc']=Time(z.mjd.to_numpy(),format='mjd',scale='utc').isot
    return z.reset_index()


def query(jd,cache_id):
    # Approximate array center in east longitude, latitude, altitude km.
    s=','.join('%.9f'%v for v in jd)
    q=dict(format='text',COMMAND="'3I;'",CENTER="'coord@399'",COORD_TYPE="'GEODETIC'",
           SITE_COORD="'21.443,-30.713,1.06'",MAKE_EPHEM='YES',TLIST="'"+s+"'",
           QUANTITIES="'1,20'",ANG_FORMAT='DEG',CSV_FORMAT='YES',EXTRA_PREC='YES')
    from hashlib import sha256
    suffix=sha256(s.encode()).hexdigest()[:12]
    p=fetch(CACHE/f'3i-{cache_id}-{suffix}.txt',HORIZ,params=q,interval=2.)
    text=p.read_text()
    assert 'C/2025 N1' in text and '$$SOE' in text
    data=pd.read_csv(StringIO(text.split('$$SOE')[1].split('$$EOE')[0]),header=None)
    assert len(data)==len(jd)
    return data[[3,4,6]].to_numpy()


def orbit(key):
    t=scans(key)
    d=schedule(t)
    print(key,d.groupby(['source','beams']).size(),flush=True)
    d=d[d.source.str.lower()=='atlas'].copy()
    assert len(d)>0
    times=d.mjd.to_numpy()+2400000.5
    jd=times[:,None]+d.duration.to_numpy()[:,None]*np.array([0,.5,1])/86400
    assert np.all(np.diff(jd.ravel())>0)
    blocks=[query(jd[i:i+16].ravel(),key) for i in range(0,len(d),16)]
    v=np.vstack(blocks).reshape(-1,3,3)
    d['rv_ms']=v[:,0,2]*1000
    d['accel']=(v[:,2,2]-v[:,0,2])*1000/d.duration
    d['drift_per_GHz']=-d.accel/LIGHT*1e9
    d['jpl_ra']=v[:,1,0]
    d['jpl_dec']=v[:,1,1]
    d['nominal_sep_arcmin']=np.hypot((d.ra*15-d.jpl_ra)*np.cos(np.deg2rad(d.dec)),d.dec-d.jpl_dec)*60
    print(d.groupby(d.utc.str[:10]).agg({'scan':'size','rv_ms':['min','max'],'drift_per_GHz':['min','max'],'nominal_sep_arcmin':['min','max']}))
    return d.assign(month=key)


def main():
    d=pd.concat([orbit(key) for key in MONTHS[1:]],ignore_index=True)
    d.to_csv(FIG/'scans.csv',index=False,float_format='%.15g')


if __name__=='__main__':main()
