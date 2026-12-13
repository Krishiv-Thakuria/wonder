"""Can the older PS1 images confirm D54946 plus H441856 without a refit?"""
from sky import AS,DATA,rows,vec,norm,elements,observer,tdb
from orbit import Fit
from ps1 import footprints,retrieve
from anchors import vmag
import numpy as np,pandas as pd
from astropy.time import Time
folder=DATA/'third'

def associated():
    a=rows()
    sel=((a['code']==b'W84')&(a['name']==b'     D54946 '))|((a['code']==b'T09')&(a['name']==b'     H441856'))
    a=a[sel]
    a=a[np.argsort(a['mjd'])]
    if len(a)!=13:raise ValueError('changed snapshot')
    return a

def solve(a):
    f=Fit(a['mjd'],a['code'],a['ra'],a['dec'],.16,epoch=56572.,limits=(52000,64000))
    return f.solve(f.initial(49.))

def discover():
    from validate import samples
    folder.mkdir(exist_ok=True)
    a=associated()
    f=solve(a)
    f.report()
    print('orbital uncertainties',samples(f.state,f.cov).std())
    print('vmag H proxy',vmag(a),vmag(a)-10*np.log10(elements(f.state)['r']))
    year=np.array([x.year for x in Time(a['mjd'],format='mjd').datetime])
    for y in np.unique(year):
        g=solve(a[year!=y])
        b=a[year==y]
        pos,cov,_=g.predict(b['mjd'],b['code'])
        print('omit',y,'predictive RMS',np.sqrt(np.mean((norm(vec(*pos.T)-vec(b['ra'],b['dec']))*AS)**2)),
              'major sigma',np.sqrt(np.linalg.eigvalsh(cov).max()),'fit rms',g.rms)
    d=footprints(f,folder)
    use=d[(d.mjd<56548.)&(d.badflag==0)]
    print('total',len(d),'earlier',len(use),'max sigma',use.sigmax.max(),flush=True)
    for r in use.itertuples():
        try:print(retrieve(r,400,folder).name,flush=True)
        except Exception as e:print('skipped',type(e),str(e)[:150])
if __name__=='__main__':discover()
