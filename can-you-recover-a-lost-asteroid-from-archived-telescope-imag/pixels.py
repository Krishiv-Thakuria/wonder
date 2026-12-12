from archive import *
from astropy.io import fits
from astropy.wcs import WCS
import sys

def path(h,kind='sciimg.fits'):
    ff=h['filefracday']; stem=f"ztf_{ff}_{int(h['field']):06d}_{h['filtercode']}_c{int(h['ccdid']):02d}_o_q{h['qid']}"
    return f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{ff[:4]}/{ff[4:8]}/{ff[8:]}/{stem}_{kind}"

def frames(target,side='last'):
    return json.loads((cache/(target.replace(' ','')+'-'+side+'.hits')).read_text())

def fetch(h,kind='sciimg.fits'):
    url=path(h,kind); size=max(120,int(h['a3']*2+60))
    fn=url.split('/')[-1]+'.cut.fits'
    b=get(url,dict(center='%.8f,%.8f'%(h['ra'],h['dec']),size=f'{size}arcsec',gzip='false'),fn)
    with fits.open(io.BytesIO(b)) as hdus:
        im=next(x for x in hdus if x.data is not None and x.data.ndim==2)
        return im.data.astype(float),im.header
if __name__=='__main__':
    for key in sys.argv[1:]:
        t,side,indices=key.split(':');hits=frames(t,side)
        for i in map(int,indices.split(',')):
            h=hits[i]
            try:
                im,hdr=fetch(h); print(t,i,im.shape,hdr.get('OBSJD'),hdr.get('MAGZP'),hdr.get('FILTER'),np.nanpercentile(im,[10,50,99]),flush=True)
            except Exception as e: print(t,i,path(h),repr(e),flush=True)
            time.sleep(.7)
