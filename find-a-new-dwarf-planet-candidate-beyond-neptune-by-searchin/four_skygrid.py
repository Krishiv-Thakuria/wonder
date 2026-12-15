"""Keep small separate fields around the trial tracks for photometric checks."""
from four_mixed import folder,pd
from plane_chips import find_archive
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
import warnings,time
from astropy.nddata import Cutout2D
def extract(w,n=601765):
    z=pd.read_csv(w/'common.csv').query('expnum==@n')
    q=find_archive(w,next(z.itertuples()))
    target=w/(q.id+'.all')
    start=time.monotonic()
    while not target.exists() and time.monotonic()<start+400:time.sleep(3)
    if not target.exists():return
    with fits.open(target,memmap=False) as hd:
        for r in z.itertuples():
            y=w/r.ref
            y.mkdir(exist_ok=True)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',FITSFixedWarning)
                for h in hd[1:]:
                    if not h.is_image or len(h.shape)!=2:continue
                    proj=WCS(h.header,naxis=2)
                    x,v=proj.all_world2pix([[r.ra0,r.dec0]],0,quiet=True)[0]
                    if min(x,v,h.shape[1]-x,h.shape[0]-v)<30:continue
                    c=Cutout2D(h.data,(x,v),(1080,1080),wcs=proj)
                    p=y/f'stars-{n}.fits'
                    hdr=c.wcs.to_header(relax=True)
                    hdr['EXTNAME']=h.name
                    fits.PrimaryHDU(c.data,header=hdr).writeto(p,overwrite=True)
                    print('sky',r.ref,h.name,c.shape,flush=True)
                    break
if __name__=='__main__':extract(folder(8950)/'045')
