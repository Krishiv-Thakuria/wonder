"""Check for Pluto-system coincidences before integrating nearby test particles."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from sky import tdb,observer,planet,C,unit,vec,norm,AS

saved=Path('measurements/ztf-pluto.csv')


def separation(d,site='I41'):
    t=tdb(d.mjd.values)
    o=observer(d.mjd.values,site)
    v=planet(t,9)-o
    for _ in range(3):v=planet(t-norm(v)/C,9)-o
    return AS*norm(vec(d.ra,d.dec)-unit(v))


def run(live=False):
    if live:
        from ztf_nightly import grid,positions,get,query,dest,build,match
        field=grid()[35]
        w=dest/'pluto'
        f=build(w)
        d=positions(get(query(*field)))
        a,q,n=match(f,d,field[:2],105.,w)
        x=a.iloc[q.member].reset_index(drop=True)
        x['group']=q.group
        x['support']=q.support
        x['r0']=1./q.g
        x.to_csv(w/'members.csv',index=False)
        print('starting',n.tolist())
    else:x=pd.read_csv(saved)
    x['sep']=separation(x)
    print(x.groupby('group').agg(dict(mjd=['size','min','max'],support='max',r0='median',sep=['median','max'])).round(4).to_string())
    print('within 1 arcsec',sum(x.sep<1.),'of',len(x),'days',np.ptp(x.mjd))
    return x


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    run(p.parse_args().live)
