"""Compare predictions for Neptune's satellite Nereid with a SkyMapper arc."""
import requests,argparse
import numpy as np,pandas as pd
from pathlib import Path
from skyfit import out,site,vec,AS,norm
from sky import tdb,planet,C,unit,observer

saved=Path('measurements/skymapper-nereid.csv')


def horizons(d,station=site):
    q=dict(format='json',COMMAND="'802'",CENTER=f"'{station}@399'",EPHEM_TYPE='OBSERVER',
           OBJ_DATA='NO',TLIST="'"+','.join('%.9f'%(x+2400000.5) for x in d.mjd)+"'",
           TLIST_TYPE='JD',TIME_TYPE='UT',ANG_FORMAT='DEG',QUANTITIES="'1,9'",EXTRA_PREC='YES',
           CSV_FORMAT='YES',TIME_DIGITS='FRACSEC')
    reply=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=q,timeout=(25,100))
    reply.raise_for_status()
    s=reply.json()['result']
    print(next(v for v in s.splitlines() if 'Target body name' in v))
    print(next(v for v in s.splitlines() if 'Center-site name' in v))
    assert 'Nereid' in s and '$$SOE' in s
    table=s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    values=np.array([[float(v) for v in row.split(',')[3:5]] for row in table])
    assert len(values)==len(d)
    return values


def test(live):
    if live:
        d=pd.read_csv(out/'009/groups.csv').sort_values('mjd')
        d=d[d.group==5610].copy()
    else:d=pd.read_csv(saved)
    xyz=vec(d.ra,d.dec)
    t=tdb(d.mjd.to_numpy())
    o=observer(d.mjd.to_numpy(),site)
    u=planet(t,8)-o
    for _ in range(3):u=planet(t-norm(u)/C,8)-o
    v=AS*norm(xyz-unit(u))
    print('Neptune offset range',min(v),max(v),flush=True)
    if live:d[['jplra','jpldec']]=horizons(d)
    err=AS*norm(xyz-vec(d.jplra,d.jpldec))
    print('positions',len(d),'arc',np.ptp(d.mjd),'residuals',err.round(4))
    print('rms',np.sqrt(np.mean(err**2)),'max',max(err))
    if live and max(err)<2:d.to_csv(out/'009/nereid.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    test(p.parse_args().live)
