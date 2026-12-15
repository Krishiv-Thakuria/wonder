"""Replay the five-date fit, rejected extra measurements and local control test."""
from galactic_case import Fit,omitted,AS,vec,norm,cols
from galactic_null import report
from pathlib import Path
import pandas as pd
import numpy as np


def read(key):
    return pd.read_csv(Path('measurements')/('plane114-'+key+'.csv'))


def main():
    d=read('input')
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=d.epoch.iloc[0],
          limits=(53000,62500)).solve(d.iloc[0][cols].values.astype(float))
    omitted(d,f)
    assert abs(f.rms-.075602)<.0002
    report(read('null'))
    print('local minimum',read('checks').sep.min(),'other singletons',read('others').sep.min())
    v=read('predictions')
    p=f.predict(v.mid.values,'W84')[0]
    assert np.max(AS*norm(vec(*p.T)-vec(v.ra0,v.dec0)))<.01
    m=read('individual')
    assert m.measid.is_unique
    x=m.merge(v[['expnum','ra0','dec0']],how='left',on='expnum',validate='many_to_one')
    x['check']=AS*norm(vec(x.ra,x.dec)-vec(x.ra0,x.dec0))
    assert np.max(abs(x.check-x.offset))<.001
    s=x[x.check<1.5].merge(read('repeat'),left_on='objectid',right_on='id',how='left',
                           suffixes=('','_mean'),validate='many_to_one')
    print('measurements',len(x),'exposures',x.expnum.nunique(),'dates',x.mid.astype(int).nunique())
    print('min distance to original positions from nearby persistent objects',read('nearby').offset.min())
    print(s[['measid','offset','mag_auto','predicted','id','ndet','deltamjd']].round(4).to_string(index=False))
    assert len(s)==5 and s.id.nunique()==3 and (s.deltamjd>1700).all()
    print('distinct new matches',sum(s.ndet==1))


if __name__=='__main__':main()
