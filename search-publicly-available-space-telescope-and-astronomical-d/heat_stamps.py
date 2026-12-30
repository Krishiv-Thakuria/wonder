"""Measure spatial displacement between unWISE infrared bands."""
from heat_data import *
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import tarfile,io
URL='https://unwise.me/cutout_fits'


def sample():
    d=pd.read_csv(OUT/'isolated.csv',dtype={'GaiaEDR3':str})
    a=pd.read_csv(OUT/'scores.csv',dtype={'GaiaEDR3':str})
    s=d[d.field].copy()
    # Match the controls to flux and W4 error, not to the excess being tested.
    a['lat']=SkyCoord(a.RA_ICRS,a.DE_ICRS,unit='deg').galactic.b.deg
    pool=a[(abs(a.z3)<1)&(abs(a.z4)<1)&(abs(a.lat)>10)]
    controls=[]
    for r in s.itertuples():
        dist=((pool.W4mag-r.W4mag)/.5)**2+((pool.e_W4mag-r.e_W4mag)/.03)**2+(
              (pool.W3mag-r.W3mag)/1.5)**2+((abs(pool.lat)-abs(r.lat))/30)**2
        i=dist.idxmin()
        ctrl=pool.loc[i].copy()
        ctrl['matched_to']=r.xrow
        controls.append(ctrl)
        pool=pool.drop(i)
    cols=['xrow','GaiaEDR3','xra','xdec','W3mag','W4mag','e_W4mag','dk3','dk4','score','lat']
    cases=s[cols].assign(matched_to=-1)
    normal=pd.DataFrame(controls)[cols+['matched_to']]
    return pd.concat([cases,normal],ignore_index=True)


def stamp(r):
    path=DIR/'stamps'/f'{int(r.xrow)}.tar.gz'
    return fetch(path,URL,params=dict(version='allwise',ra=f'{r.xra:.7f}',dec=f'{r.xdec:.7f}',
               size=61,bands='1234',file_img_m='on'),interval=.55)


def read_stamp(r):
    images={}
    with tarfile.open(stamp(r),mode='r:gz') as tar:
        for m in tar:
            if not m.isfile() or m.size>200000 or not m.name.endswith('-img-m.fits'):continue
            band=int(m.name.split('-w')[-1][0])
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                im=h[0].data.astype(float)
                w=WCS(h[0].header).celestial
                xy=w.world_to_pixel_values(r.xra,r.xdec)
                # Keep the most centered tile in areas of overlap.
                ds=np.linalg.norm(np.array(xy)-np.array(im.shape[::-1])/2)
                if band not in images or ds<images[band][-1]:images[band]=(im,w,xy,ds)
    assert set(images)=={1,2,3,4}
    return images


if __name__=='__main__':
    a=sample()
    a.to_csv(OUT/'experiments.csv',index=False)
    for i,r in enumerate(a.itertuples()):
        print(i+1,r.xrow,flush=True)
        im=read_stamp(r)
