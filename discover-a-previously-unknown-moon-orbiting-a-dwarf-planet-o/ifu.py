"""Independent wavelength-band repeatability in public JWST cubes."""
from astropy.io import fits
from webb import *
from frames import *
import warnings
warnings.filterwarnings('ignore',message='All-NaN slice encountered')
def readcube(f):
    with fits.open(f) as h:
        img=h['SCI'].data.astype(float)
        hdr=h['SCI'].header
        wave=hdr['CRVAL3']+(1+np.arange(len(img))-hdr['CRPIX3'])*hdr['CDELT3']
        img[(h['DQ'].data&1)!=0]=np.nan
        return img,wave
bands=[(.9,1.4),(1.4,1.8),(1.8,2.4),(2.4,2.8),(3.4,4.1),(4.1,4.9)]
def extract(f):
    img,wave=readcube(f)
    imgs=np.stack([np.nanmedian(img[(wave>=l)&(wave<h)],axis=0) for l,h in bands])
    base=np.nanmedian(imgs[:4],axis=0)
    j,i=np.unravel_index(np.nanargmax(base),base.shape)
    sub=imgs[:,j-10:j+11,i-10:i+11]
    yy,xx=np.mgrid[-10:11,-10:11]
    sub-=np.nanmedian(sub[:,np.hypot(xx,yy)>7],axis=1)[:,None,None]
    return i,j,sub
if __name__=='__main__':
    for name,key in cubes():
        f=cache/(name+'.fits')
        if not f.exists():continue
        i,j,v=extract(f)
        print(name,i,j,v.shape)
        print(np.round(v[:,10,10],2))
        for a in v[:3]:
            print(np.round(a[8:13,8:13]/a[10,10],2))
