"""Compact replay of two apparent 93 and 105 au associations rejected by unused images."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from season_flux import recover
from season_images import frames,request,score
from season_support import gaps
from survey_api import ROOT
from orbit import Fit
from sky import elements

TAG='0002-2215-38197'
tables=Path(__file__).with_name('measurements')


def run(images=True,second=False,ps1=False):
    prefix='rejected105' if second else 'rejected'
    tag='0007-348-12861' if second else TAG
    d=pd.read_csv(tables/(prefix+'-five.csv'))
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=56576.51801034439 if second else 56564.61796959822,
          limits=(54500,61900) if ps1 else None)
    initial=np.array([92.7953,-.196,.82235,-.000814,.00107441,-.00107485])
    if second:
        initial=np.array([105.363616,-1.020504,-1.048140,-.000515429,-.001332769,.000157841])
    f.solve(initial)
    print('five positions',elements(f.state),'RMS',f.rms)
    print(gaps(tag,d,f.state,f.epoch).round(4).to_string(index=False))
    p=pd.read_csv(tables/(prefix+'-test.csv')).sort_values('sigma')
    pos,cov,_=f.predict(p.mid.to_numpy(),'W84')
    np.testing.assert_allclose(pos,p[['ra','dec']].to_numpy(),atol=1.e-7,rtol=0.)
    np.testing.assert_allclose(np.sqrt(np.linalg.eigvalsh(cov)[:,1]),p.sigma,atol=1.e-5,rtol=0.)
    if not images:return
    dest=ROOT/'case-replay'
    (dest/'support').mkdir(exist_ok=True,parents=True)
    if ps1:
        from fink_tests import images as follow
        target=ROOT/'fifth'/(tag+'-ps1')
        target.mkdir(parents=True,exist_ok=True)
        follow(f,target,64)
    p.to_csv(dest/'support'/(tag+'-pred.csv'),index=False)
    visits=[]
    for r in p.itertuples():
        label='season-'+tag+'-'+str(r.expnum)
        path=request(label,r.ra,r.dec,size=144)
        frame=next(v for v in frames(path) if v[0]['expnum']==r.expnum)
        result=score(frame,[r.ra,r.dec])
        visits.append(dict(target=True,expected=r.expected,pred_exp=r.expnum,
                           sigma=r.sigma,**result))
    pd.DataFrame(visits).to_csv(dest/(tag+'-legacy.csv'),index=False)
    recover(tag,folder=dest,fitted=(f,d))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--astrometry-only',action='store_true')
    p.add_argument('--second',action='store_true',help='105 au case')
    p.add_argument('--ps1',action='store_true')
    a=p.parse_args()
    run(not a.astrometry_only,a.second,a.ps1)
