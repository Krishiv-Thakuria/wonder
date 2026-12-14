"""Recompute qualifying ellipses and test the six unaveraged centroids."""
from pathlib import Path
import argparse
import numpy as np,pandas as pd
from ztf_ellipse import saved,evaluate,cols,Fit,site,elements
from ztf_fit import predict,rms,norm
from ztf_follow import photometry
from ztf_controls import truth
from known import Catalog

rep=Path('measurements')


def run(live=False):
    if live:
        q=pd.read_csv(saved/'qualified.csv')
        ids=sorted(set(' '.join(q.ids+' '+q.other).split()))
        photometry(ids).to_csv(rep/'ellipse-photometry.csv',index=False)
        q.to_csv(rep/'ellipse-short.csv',index=False)
        for f in ['inside','targets']:
            b=pd.read_csv(saved/(f+'.csv'))
            b[b.id.isin(ids)].to_csv(rep/('ellipse-'+f+'.csv'),index=False)
        alltests=pd.read_csv(saved/'all.csv')
        alltests.drop(columns=cols).to_csv(rep/'ellipse-tests.csv',index=False)
    q=pd.read_csv(rep/'ellipse-short.csv')
    x=pd.read_csv(rep/'ellipse-inside.csv').set_index('id')
    b=pd.read_csv(rep/'ellipse-targets.csv').set_index('id')
    z=pd.read_csv(rep/'ellipse-photometry.csv')
    a=pd.read_csv(rep/'ellipse-tests.csv')
    m=a[(a.a>0)&(a.q>8)&(a.rms<.34)&(a.minor<2.)&(a.major<40.)&(a.closest<3.)]
    assert len(m)==len(q) and set(m.trial)==set(q.trial)
    for _,r in q.iterrows():
        rec=evaluate(r,x.loc[r.ids.split()],b.loc[r.other])
        np.testing.assert_allclose([rec[k] for k in ['distance','major','minor','closest']],
                                   r[['distance','major','minor','closest']].values.astype(float),atol=1.e-4)
        print('seed',r.trial,'shift',r.best,'offset',rec['distance'],'normalized',rec['closest'])
        d=z[z.oid.isin(r.ids.split()+[r.other])].sort_values('mjd')
        print('raw',len(d),'positive',sum(d.isdiffpos==1))
        if r.best!=0.:continue
        assert (d.isdiffpos==1).all()
        lo,hi=min(d.mjd)-1,max(d.mjd)+1
        states=r[cols].to_numpy(dtype=float)
        before=d[d.oid!=r.other]
        outside=d[d.oid==r.other]
        def solve(data):
            return Fit(data.mjd.values,site,data.ra.values,data.dec.values,.2,
                       epoch=r.epoch,limits=(lo,hi)).solve(states)
        f=solve(before)
        err,s=predict(f,outside)
        joint=solve(d)
        dd=truth(Catalog(),1,d)[0]
        print('outside errors',err,'outside sigma',s)
        print('nights',d.mjd.astype(int).nunique(),'span',np.ptp(d.mjd),'orbit',elements(joint.state))
        print('joint rms',joint.rms,'worst',max(norm(joint.res)),'catalog',rms(dd),'worst',max(dd))
        print('r range',d[d.fid==2].magpsf.min(),d[d.fid==2].magpsf.max())
        assert joint.rms<.35 and max(dd)<1.25


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    run(p.parse_args().live)
