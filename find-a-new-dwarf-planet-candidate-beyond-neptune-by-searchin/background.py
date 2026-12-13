"""Independent PS1 stacks at the DECam predictions, plus DR10 context."""
import numpy as np,pandas as pd,requests,time,warnings
from astropy.wcs import WCS,FITSFixedWarning
from astropy.io import fits
from scipy.ndimage import map_coordinates
from ps1 import base,retrieve
from sky import DATA,norm
from ps1_measure import filtered
from control import reference
from pixels import unproject

def images(row):
    tag=row.id.split('_ooi')[0]
    path=DATA/(tag+'.stack.txt')
    if not path.exists():
        r=requests.get(base+'ps1filenames.py',params=dict(ra=row.pred_ra,dec=row.pred_dec,filters='gri',type='stack'),timeout=120)
        r.raise_for_status()
        path.write_bytes(r.content)
        time.sleep(3)
    df=pd.read_csv(path,sep=r'\s+')
    df['pred_ra']=row.pred_ra
    df['pred_dec']=row.pred_dec
    cache=DATA/tag
    cache.mkdir(exist_ok=True)
    for r in df.drop_duplicates('filter').itertuples():
        p=retrieve(r,320,cache)
        h=fits.getheader(p)
        data=fits.getdata(p).astype(float)
        if 'BOFFSET' in h and 'BSOFTEN' in h:
            data=h['BOFFSET']+2*h['BSOFTEN']*np.sinh(data*np.log(10)/2.5)
        yield 'PS1',r.filter,h,data,2.1
    # DR10 can include the same DECam exposure, so interpret it separately.
    p=reference(tag,row.pred_ra,row.pred_dec)
    h=fits.getheader(p)
    for b,a in zip('griz',fits.getdata(p)):yield 'DR10',b,h,a,1.8

def analyse(row):
    offsets=np.mgrid[-8:9,-8:9].reshape(2,-1).T*3.
    offsets=np.vstack([[0.,0.],[row.east,row.north],offsets[norm(offsets)>4]])
    world=unproject(offsets,[row.pred_ra,row.pred_dec])
    out=[]
    for survey,band,h,data,sig in images(row):
        result=filtered(data,sig)
        if result is None:continue
        f,good,_=result
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            pix=WCS(h,naxis=2).all_world2pix(world,0,quiet=True).T[::-1]
        z=map_coordinates(f,pix,order=1)
        z[map_coordinates(good.astype(float),pix,order=1)<.999]=np.nan
        out.append(dict(id=row.id,band=band,survey=survey,fixed=z[0],fitted=z[1],
                        n=np.isfinite(z[2:]).sum(),higher=sum(z[2:]>=z[0])))
    return out
if __name__=='__main__':
    rows=pd.read_csv(DATA/'measurements.csv')
    for row in rows.sort_values('sn',ascending=False).itertuples():
        try:
            entry=pd.DataFrame(analyse(row))
            entry.to_csv(DATA/(row.id+'.bg.csv'),index=False)
            print(entry.round(3).to_string(index=False),flush=True)
        except Exception as e:print(row.id,'error',repr(e)[:200],flush=True)
