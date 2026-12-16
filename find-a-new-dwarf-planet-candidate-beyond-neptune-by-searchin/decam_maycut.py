"""Extract the entire May motion corridor and a later reference from DECam."""
from decam_may import *
import reflex_mosaic as camera
from decam import fits,WCS,FITSFixedWarning,warnings
from types import SimpleNamespace
directory=target/'may'
def extract(p,num,exp):
    images={}
    rows=[]
    corners=np.array([[ra,dec] for ra in [exp.rmin.min(),exp.rmax.max()] for dec in [exp.dmin.min(),exp.dmax.max()]])
    with fits.open(p,memmap=False) as hd:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            for h in hd[1:]:
                if not h.is_image or len(h.shape)!=2:continue
                w=WCS(h.header,naxis=2)
                xy=w.all_world2pix(corners,0,quiet=True)
                if not np.isfinite(xy).all():continue
                x,y=np.maximum(0,np.floor(xy.min(axis=0))-120).astype(int)
                i,j=np.minimum(h.shape[::-1],np.ceil(xy.max(axis=0))+121).astype(int)
                if min(i-x,j-y)<30:continue
                if (i-x)*(j-y)>1800000:raise ValueError('check projection')
                a=h.data[y:j,x:i].copy()
                images[h.name]=a
                rows.append(dict(expnum=num,chip=h.name,x=int(x),y=int(y),nrow=j-y,ncol=i-x,
                      wcs=w.to_header(relax=True).tostring(sep='\n',padding=False)))
                print(num,h.name,x,y,i,j,a.shape,flush=True)
    path=directory/f'{num}.npz'
    np.savez_compressed(path,**images)
    with np.load(path) as d:
        for k,v in images.items():assert np.array_equal(d[k],v,equal_nan=True)
    pd.DataFrame(rows).to_csv(path.with_suffix('.csv'),index=False)
    return bool(rows)
def fetch_images(nums):
    directory.mkdir(exist_ok=True,parents=True)
    camera.folder=directory
    exp,st,v,e=curve(verify(),False)
    a=all_visits()
    a=a[a.expnum.isin(nums)].copy()
    a['ra0']=269.56633
    a['dec0']=-27.04858
    a['mid']=a.mjd+a.exptime/172800.
    a.to_csv(directory/'plan.csv',index=False)
    for num in nums:
        if (ROOT/'halt').exists() or (target/'stop').exists() or (directory/'stop').exists():return
        if (directory/f'{num}.npz').exists():continue
        r=next(a[a.expnum==num].itertuples())
        for retry in range(3):
            if (ROOT/'halt').exists() or (directory/'stop').exists():return
            try:
                img=camera.get(r)
                break
            except (requests.ConnectionError,requests.Timeout,requests.exceptions.ChunkedEncodingError) as exc:
                print(type(exc).__name__,str(exc)[:120],flush=True)
                if retry==2:raise
                time.sleep(117*(retry+1))
        if img is None:continue
        ok=extract(img,num,exp)
        img.unlink()
        if num!=nums[-1]:time.sleep(72)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('nums',type=int,nargs='+')
    fetch_images(p.parse_args().nums)
