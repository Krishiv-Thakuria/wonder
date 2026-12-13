"""An independent two-season association in DECam, potentially GCT0247."""
from sky import DATA,AS,vec,basis,tdb,observer,norm,rows,elements
import numpy as np,pandas as pd
from astropy.time import Time
from orbit import Fit
from ps1 import footprints,retrieve
import argparse
folder=DATA/'second'

def link():
    a=rows()
    a=a[(a['code']==b'W84')&np.isin(a['name'],[b'     S002102',b'     H407552'])]
    a=a[np.argsort(a['mjd'])]
    if len(a)!=14: raise ValueError('MPC snapshot changed')
    f=Fit(a['mjd'],a['code'],a['ra'],a['dec'],.18,epoch=56500.,limits=(52500,64000))
    return f.solve(f.initial(47.)),a

def discover():
    folder.mkdir(exist_ok=True)
    f,a=link()
    f.report()
    from validate import samples
    print('1 sigma local linear covariance',samples(f.state,f.cov).std())
    d=footprints(f,folder)
    print('frames',len(d),d.groupby([np.floor((d.mjd-55197)/365.25).astype(int)+2010,'filter']).size().unstack())
    for r in d[(d.mjd>=55927)&(d.badflag==0)].itertuples():
        try:print(retrieve(r,480,folder).name,flush=True)
        except Exception as e: print('skipped',type(e),str(e)[:160])

if __name__=='__main__': discover()
