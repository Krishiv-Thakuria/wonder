"""Compact replay of an apparent 93 au association rejected by unused images."""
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


def run(images=True):
    d=pd.read_csv(tables/'rejected-five.csv')
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=56564.61796959822)
    initial=np.array([92.7953,-.196,.82235,-.000814,.00107441,-.00107485])
    f.solve(initial)
    print('five positions',elements(f.state),'RMS',f.rms)
    print(gaps(TAG,d,f.state,f.epoch).round(4).to_string(index=False))
    p=pd.read_csv(tables/'rejected-test.csv').sort_values('sigma')
    pos,cov,_=f.predict(p.mid.to_numpy(),'W84')
    np.testing.assert_allclose(pos,p[['ra','dec']].to_numpy(),atol=1.e-7,rtol=0.)
    np.testing.assert_allclose(np.sqrt(np.linalg.eigvalsh(cov)[:,1]),p.sigma,atol=1.e-5,rtol=0.)
    if not images:return
    dest=ROOT/'case-replay'
    (dest/'support').mkdir(exist_ok=True,parents=True)
    p.to_csv(dest/'support'/(TAG+'-pred.csv'),index=False)
    visits=[]
    for r in p.itertuples():
        label='season-'+TAG+'-'+str(r.expnum)
        path=request(label,r.ra,r.dec,size=144)
        frame=next(v for v in frames(path) if v[0]['expnum']==r.expnum)
        result=score(frame,[r.ra,r.dec])
        visits.append(dict(target=True,expected=r.expected,pred_exp=r.expnum,
                           sigma=r.sigma,**result))
    pd.DataFrame(visits).to_csv(dest/(TAG+'-legacy.csv'),index=False)
    recover(TAG,folder=dest,fitted=(f,d))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--astrometry-only',action='store_true')
    run(not p.parse_args().astrometry_only)
