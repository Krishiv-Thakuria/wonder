"""Test the 2018 recovery and identify GCT0280 using prior public positions."""
from b1_archive import folder,model
from b1_orbit import solve,predict,withhold,log,uncertainty
from b1_full import test
from conventions import fetch
from astropy.time import Time
import argparse
import numpy as np,pandas as pd


def published():
    name='mpc_all_20261210_wave2_part7_part1_catalog_objects.psv'
    lines=[s.split('|') for s in fetch(name).read_text().splitlines() if s.startswith('GCT0280|')]
    assert len(lines)==12
    return pd.DataFrame(dict(mjd=Time([v[3] for v in lines],format='isot').mjd,
                 ra=[float(v[4]) for v in lines],dec=[float(v[5]) for v in lines],
                 station=[v[2] for v in lines]))


def analyze(prior=True):
    folder.mkdir(exist_ok=True,parents=True)
    x=pd.read_csv('measurements/b1_extended.csv')
    y=pd.read_csv('measurements/b1_2018.csv')
    d=pd.concat([x,y],ignore_index=True).sort_values('mjd').reset_index(drop=True)
    f=solve(d,model())
    log(f)
    z=withhold(d,f)
    z.to_csv(folder/'five.csv',index=False,float_format='%.10f')
    print('nights',d.mjd.astype(int).nunique(),'sources',len(d))
    print('one weight per night')
    alt=solve(d,f,.2*np.sqrt(d.groupby(d.mjd.astype(int)).mjd.transform('size').to_numpy()))
    log(alt)
    for year,q in d.groupby('year'):
        t=d[d.year!=year]
        g=solve(t,alt,.2*np.sqrt(t.groupby(t.mjd.astype(int)).mjd.transform('size').to_numpy()))
        a,m=test(g,q)
        print('omit',year,'rms',round(np.mean(a*a)**.5,4),'max',round(a.max(),4),'major',round(np.median(m),3))
    dates=[f'{k}-09-15' for k in range(2022,2030)]
    p=predict(f,dates)
    a=predict(alt,dates)
    p['cap_major'],p['cap_ra'],p['cap_dec']=a.major,a.ra,a.dec
    p.to_csv(folder/'five-forecast.csv',index=False,float_format='%.9f')
    np.savez(folder/'five.npz',epoch=f.epoch,state=f.state,cov=f.cov)
    if prior:
        # A positional identity test, without adding a single published point.
        r=published()
        v=solve(d[d.year!=2019],f)
        r['distance'],r['sigma']=test(v,r)
        r['all'],_=test(f,r)
        r['dt']=np.min(abs(r.mjd.to_numpy()[:,None]-d.mjd.to_numpy()),axis=1)*86400
        for label in ['distance','all']:
            print('Cerati',label,'n',len(r),'RMS',np.mean(r[label]**2)**.5,'max',r[label].max())
        print('same exposures within 2 s',sum(r.dt<2),'of',len(r))
        print('new nights relative to part 7',sorted(set(d[d.year==2019].mjd.astype(int))-set(r.mjd.astype(int))))
        print(r.round(5).to_string(index=False))
    uncertainty(alt)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--offline',action='store_true')
    analyze(not parser.parse_args().offline)
