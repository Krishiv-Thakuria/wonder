"""Test the original ITF visit positions for deep, persistent background light."""
from survivor_ps1 import targets,additional
from survivors import candidate
from sky import DATA,norm,vec,lonlat
from control import reference
from ps1_measure import filtered
from pixels import unproject,mad
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from scipy.ndimage import map_coordinates
import numpy as np,pandas as pd,warnings

def score(tag,p):
    path=reference(tag,*p)
    a=fits.getdata(path)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(fits.getheader(path),naxis=2)
    offsets=np.mgrid[-8:9,-8:9].reshape(2,-1).T*3.
    offsets=np.vstack([[0.,0.],offsets[norm(offsets)>4]])
    xy=w.all_world2pix(unproject(offsets,p),0,quiet=True).T[::-1]
    vals={}
    for band,im in zip('griz',a):
        res=filtered(im,1.8)
        if res is None:continue
        field,ok,noise=res
        score=map_coordinates(field,xy,order=1)
        score[map_coordinates(ok.astype(float),xy,order=1)<.999]=np.nan
        if np.isfinite(score[0]):vals[band]=score
    if not vals:return {}
    z=np.sum(list(vals.values()),axis=0)
    z=(z-np.nanmedian(z[1:]))/mad(z[1:])
    return dict(**{k:v[0] for k,v in vals.items()},score=z[0],higher=sum(z[1:]>=z[0]),n=np.isfinite(z[1:]).sum())

def run(sample=targets,filename='prior-sources.csv'):
    out=[]
    for tag,seed in sample:
        f,d,st=candidate(tag,seed)
        for name in np.unique(d['name']):
            group=d[d['name']==name]
            year=Time(group['mjd'].mean(),format='mjd').datetime.year
            origin=lonlat(vec(group['ra'],group['dec']).mean(axis=0))
            code=group['code'][0].decode()
            try:
                s=score('prior-%d-%d'%(seed,year),origin)
                print(seed,year,code,'score',round(s.get('score',np.nan),3),flush=True)
                out.append(dict(seed=seed,year=year,code=code,name=name.decode().strip(),ra=origin[0],dec=origin[1],**s))
                pd.DataFrame(out).to_csv(DATA/filename,index=False)
            except Exception as err:print('missing',seed,year,repr(err)[:150])
    print(pd.DataFrame(out).sort_values(['seed','year']).round(3).to_string(index=False))
if __name__=='__main__':
    import sys
    if '--seconds' in sys.argv:run(additional,'seconds-prior.csv')
    else:run()
