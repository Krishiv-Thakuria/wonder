"""Test individual observations in both surveys against a satellite ephemeris."""
import time,argparse
from pathlib import Path
import numpy as np,pandas as pd
from sky_moon import horizons,out,norm,vec,AS
from skymapper import get
from ztf_nightly import dest
from ztf_follow import photometry

saved=Path('measurements')


def fetch():
    w=out/'009'
    d=pd.read_csv(w/'nereid.csv')
    oids=','.join(str(z) for z in sorted(d.object_id))
    sql=('SELECT p.object_id,p.image_id,p.ra_img,p.decl_img,p.mag_psf,p.e_mag_psf,p.flags,p.filter,p.img_qual,i.date,i.exp_time FROM dr4.photometry AS p JOIN dr4.images AS i ON i.image_id=p.image_id WHERE p.object_id IN ('+oids+')')
    raw=get(sql)
    x=raw.rename(columns={'ra_img':'ra','decl_img':'dec'}).copy()
    x['mjd']=x.date+x.exp_time/172800.
    x=x.sort_values('mjd').reset_index(drop=True)
    z=dest/'023'
    b=pd.read_csv(z/'nereid.csv')
    a=photometry(sorted(b.id)).sort_values('mjd').reset_index(drop=True)
    for i,(tag,v,site) in enumerate([('sky',x,'Q55'),('ztf',a,'I41')]):
        path=w/('ephem-'+tag+'.csv')
        if path.exists():continue
        if i:time.sleep(12)
        u=v.drop_duplicates('mjd').copy()
        parts=[]
        for j in range(0,len(u),32):
            cache=w/f'{tag}-{j}.csv'
            if not cache.exists():
                if j:time.sleep(12)
                pd.DataFrame(horizons(u.iloc[j:j+32],site),columns=['ra','dec']).to_csv(cache,index=False)
            parts.append(pd.read_csv(cache).values)
        r=np.vstack(parts)
        u[['jplra','jpldec']]=r
        v=v.merge(u[['mjd','jplra','jpldec']],on='mjd',validate='many_to_one')
        v.to_csv(path,index=False)


def replay(live):
    if live:fetch()
    for tag in ['sky','ztf']:
        p=out/'009'/('ephem-'+tag+'.csv') if live else saved/('nereid-'+tag+'.csv')
        d=pd.read_csv(p)
        d['offset']=AS*norm(vec(d.ra,d.dec)-vec(d.jplra,d.jpldec))
        print(tag,'exposures',d.mjd.nunique(),'dates',d.mjd.astype(int).nunique(),'arc',np.ptp(d.mjd),
              'residual count',len(d),'RMS',np.sqrt(np.mean(d.offset**2)),'max',max(d.offset),
              'below 1.5',sum(d.offset<1.5),flush=True)
        print(d.nlargest(3,'offset')[['ra','dec','mjd','offset']].round(6).to_string(index=False),flush=True)
        if tag=='ztf':assert (d.isdiffpos==1).all()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    replay(p.parse_args().live)
