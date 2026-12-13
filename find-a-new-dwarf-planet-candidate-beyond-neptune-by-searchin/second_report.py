"""Evaluate the common PS1 path and compare it to the published GCT catalog."""
import requests,io
import numpy as np,pandas as pd
from second import link,folder
from second_stack import mode
from sky import DATA,AS,vec,norm,elements
from pixels import mad

def compare():
    f,_=link()
    s=mode(f)
    f.state-=1.12*s
    print('provisional', {k:round(float(v),5) for k,v in elements(f.state).items()})
    t=np.array([55280.,55660.,55990.,56330.,56740.,58541.])
    p,cov,_=f.predict(t,'F51')
    f.state-=.03*s
    p0,_,_=f.predict(t,'F51')
    print('MJD, major sigma, change in arcsec from fixed prediction to test peak')
    print(np.column_stack([t,np.sqrt(np.linalg.eigvalsh(cov)[:,1]),norm(vec(*p.T)-vec(*p0.T))*AS]).round(3))
    path=folder/'catalog.csv'
    if not path.exists():
        url='https://raw.githubusercontent.com/macrogrants/skydex/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/catalog.csv'
        r=requests.get(url,timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    cat=pd.read_csv(path)
    print('first observation 2013-03-16')
    print(cat[cat.first_obs=='2013-03-16'].to_string(index=False))

def joint():
    arrays=[]
    data=[]
    for x in ['train','test']:
        d=pd.read_csv(folder/(x+'.csv'))
        saved=np.load(folder/(x+'.npz'))
        i=np.argmin(abs(saved['grid']+1.12))
        assert abs(saved['grid'][i]+1.12)<.00001
        arrays.append(saved['signal'][:,:,i])
        data.append(d)
    a=np.vstack(arrays)
    stat=pd.concat(data,ignore_index=True)
    w=stat.weight.values
    def estimate(keep):
        sel=keep&np.isfinite(a[:,0])
        weight=w[sel,None]
        den=np.sqrt(np.sum((np.isfinite(a[sel])*weight)**2,axis=0))
        value=np.nansum(a[sel]*weight,axis=0)/np.maximum(.0001,den)
        center=np.median(value[1:])
        score=(value[0]-center)/mad(value[1:])
        return int(sel.sum()),float(score),sum(value[1:]>=value[0]),float((value[0]-center)/den[0])
    print('post-selection diagnostic only, fixed to the early image optimized orbit')
    print('useful, robust score, control exceedances, relative amplitude',estimate(w>0))
    for band in 'grizy':
        print(band,estimate(stat.band.values==band))
    for y in np.unique(stat.year):
        print('excluding',y,estimate(stat.year.values!=y))
if __name__=='__main__':joint();compare()
