"""Test the DAD recovery with the public GCT0072 astrometry outside the search dates."""
from pathlib import Path
import argparse
import pandas as pd,numpy as np
from astropy.time import Time
from conventions import fetch
from dad_local import measured
from dad_prior import cross
from sky import AS,norm,vec,elements
from orbit import Fit

target='G5sJ2Bj'
prior='mpc_all_20261210_wave2_part11_part1_catalog_objects.psv'
saved=Path('measurements')


def public():
    out=[]
    for row in fetch(prior).read_text().splitlines():
        a=row.split('|')
        if 'GCT0072' not in a:continue
        i=a.index('GCT0072')
        out.append(('GCT0072',a[i+2],a[i+3],float(a[i+4]),float(a[i+5])))
    p=pd.DataFrame(out,columns=['name','code','date','ra','dec'])
    p['mjd']=Time(p.date.tolist(),format='isot').mjd
    return p.sort_values('mjd').reset_index(drop=True)


def report(live=False):
    p=public()
    path=saved/'dad-0072-search.csv'
    if live:
        d=measured(target,threshold=1.5)
        d.to_csv(path,index=False)
    else:d=pd.read_csv(path)
    direct=cross(d,p[p.code=='W84'].reset_index(drop=True))
    print('published',len(p),'direct coincidences',len(direct),flush=True)
    if len(direct):print(direct.round(5).to_string(index=False))
    # Exclude all public observations on our search nights. Keep the
    # earlier 568 pair, the June 24 W84 visit and the 2019 observations.
    t=d.mjd.values
    u=p[np.min(abs(p.mjd.values[:,None]-t),axis=1)>.65].copy()
    assert len(u)>=5 and u.mjd.astype(int).nunique()>=4
    f=Fit(u.mjd.to_numpy(),u.code.values.astype('S3'),u.ra.to_numpy(),u.dec.to_numpy(),.16)
    f.solve(f.initial(44.))
    print('public outside',len(u),'rms',f.rms,'elements',elements(f.state))
    t=d.mjd.to_numpy()
    rd,c,_=f.predict(t,'W84')
    d['sep']=AS*norm(vec(*rd.T)-vec(d.ra,d.dec))
    d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    d['previous']=d.id.isin(direct.id) if len(direct) else False
    print(d[['id','mjd','mag','sep','sigma','previous']].round(5).to_string(index=False),flush=True)
    q=d[d.sep<.7]
    print('within 0.7',len(q),'nights',q.mjd.astype(int).nunique(),'unshared',sum(~q.previous),'worst',q.sep.max())
    assert len(direct)==4 and len(q)==14 and q.mjd.nunique()==len(q)
    assert q.sep.max()<.34 and np.allclose(elements(f.state)['a'],43.8983,atol=.05)
    print('nightly motion in arcsec, predicted independently')
    for day,g in q.groupby(q.mjd.astype(int)):
        if len(g)<2:continue
        first,last=g.index[[0,-1]]
        actual=AS*(vec(d.ra.at[last],d.dec.at[last])-vec(d.ra.at[first],d.dec.at[first]))
        expected=AS*(vec(*rd[last])-vec(*rd[first]))
        print(day,len(g),round(norm(actual),3),round(norm(expected),3),round(norm(actual-expected),3))
    return d


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    report(p.parse_args().live)
