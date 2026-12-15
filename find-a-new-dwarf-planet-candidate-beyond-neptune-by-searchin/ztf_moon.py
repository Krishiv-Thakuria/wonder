"""Check for additional Nereid tracks in ZTF with the Palomar observer."""
from pathlib import Path
import argparse
import numpy as np,pandas as pd
from sky_moon import horizons,tdb,observer,planet,C,norm,vec,AS,unit
from ztf_nightly import dest

saved=Path('measurements/ztf-nereid.csv')


def run(live):
    w=dest/'023'
    if live:
        d=pd.read_csv(w/'members.csv').sort_values('mjd')
        d[['jplra','jpldec']]=horizons(d,'I41')
    else:d=pd.read_csv(saved)
    xyz=vec(d.ra,d.dec)
    t=tdb(d.mjd.values)
    o=observer(d.mjd.values,'I41')
    u=planet(t,8)-o
    for _ in range(3):u=planet(t-norm(u)/C,8)-o
    d['neptune']=AS*norm(xyz-unit(u))
    d['nereid']=AS*norm(xyz-vec(d.jplra,d.jpldec))
    print(d.groupby('group').agg(dict(mjd=['min','max','size'],neptune=['min','max'],nereid=['median','max'])).round(4))
    print('inside 1.5',sum(d.nereid<1.5),'rms',np.sqrt(np.mean(d.nereid**2)),flush=True)
    if live:d.to_csv(w/'nereid.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    run(p.parse_args().live)
