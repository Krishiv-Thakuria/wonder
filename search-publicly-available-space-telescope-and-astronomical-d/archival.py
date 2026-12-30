"""Search archival full-frame images for repetitions of the off-center dips."""
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter,uniform_filter1d
from scipy.signal import find_peaks
import numpy as np
from products import filenames
from download import lightcurve
from cutouts import POS,EXTRA,cutout
from scan import mad,read
from common import C

MONO=872529354
REPEAT=22868366
DIRECT={MONO:[62,63,99],REPEAT:[33,34,61,87,88,109]}


def photometry(tic,s):
    if s in DIRECT[tic]:
        m,t,c,ok,f,e=read(lightcurve(filenames(s)[tic]))
        return t[ok],f[0,ok]
    with fits.open(cutout(tic,s)) as h:
        w=WCS(h[2].header,naxis=2)
        x,y=w.world_to_pixel_values(*POS[tic])
        d=h[1].data
        image=d['FLUX'].astype(float)
        ok=(d['QUALITY']==0)&np.isfinite(d['TIME'])&np.isfinite(image).all(axis=(1,2))
        t=d['TIME'][ok]
        image=image[ok]
        yy,xx=np.indices(image.shape[1:])
        r=np.hypot(xx-x,yy-y)
        weights=np.exp(-.5*(r/.8)**2)
        weights/=np.sum(weights**2)
        diff=image-np.median(image,axis=0)
        sky=np.median(diff[:,r>2.5],axis=1)
        return t,np.sum(weights*diff,axis=(1,2))-sky*weights.sum()


def peaks(t,y):
    dt=np.median(np.diff(t))
    trend=median_filter(y,size=2*int(.65/dt)+1,mode='nearest')
    width=max(1,int(1/24/dt))
    smooth=uniform_filter1d(trend-y,width)
    ix=find_peaks(smooth,distance=int(.8/dt))[0]
    ix=ix[np.argsort(-smooth[ix])]
    return smooth,mad(smooth),ix


if __name__=='__main__':
    for tic in [MONO,REPEAT]:
        for s in sorted(DIRECT[tic]+EXTRA[tic]):
            if s not in DIRECT[tic] and not (C/f'ffi/{tic}-{s}.fits').exists():continue
            t,y=photometry(tic,s)
            z,scatter,ix=peaks(t,y)
            print(tic,s,len(t),round(t[0],3),round(t[-1],3),round(scatter,2),
                  ' '.join(f'{t[i]:.4f}/{z[i]:.1f}' for i in ix[:5]),flush=True)
