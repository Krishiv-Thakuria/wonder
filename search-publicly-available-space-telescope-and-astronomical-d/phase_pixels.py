"""Locate the orbital fundamental in individual pixels for two orientations."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from controls import RESULT
from field import pixels,target
from illumination import design, TIC


def measure(sector,phase):
    row=target(TIC,sector)
    with fits.open(pixels(row)) as h:
        d=h[1].data
        ok=(d['QUALITY']==0)&np.isfinite(d['TIME'])&np.isfinite(d['FLUX']).all(axis=(1,2))
        t=d['TIME'][ok]
        cube=d['FLUX'][ok].astype(float)
        aperture=(h[2].data&2)>0
        w=WCS(h[2].header,naxis=2)
        x,y=w.world_to_pixel_values(row.RA,row.Dec)
    X=design(t)
    flux=cube.reshape(len(t),-1)
    centroids=[]
    for k in np.unique(np.floor(t)):
        mask=np.floor(t)==k
        if mask.sum()<100:continue
        fit=np.column_stack((np.ones(mask.sum()),t[mask]-k,X[mask]))
        beta=np.linalg.lstsq(fit,flux[mask],rcond=None)[0]
        centroids.append(np.cos(2*np.pi*phase)*beta[2]+np.sin(2*np.pi*phase)*beta[3])
    response=np.median(centroids,axis=0).reshape(aperture.shape)
    yp,xp=np.unravel_index(response.argmax(),response.shape)
    return dict(sector=sector,x=x.item(),y=y.item(),peak_x=xp,peak_y=yp,
                separation_px=np.hypot(xp-x,yp-y),in_aperture=aperture[yp,xp],
                peak_e_s=response[yp,xp],bg_mad=1.4826*np.median(abs(response[~aperture])))


if __name__=='__main__':
    table=pd.read_csv(RESULT/'illumination.csv')
    sel=table[(table.stream=='SAP')&(table.block_hours==24)]
    rows=[measure(s,sel[sel.sector==s].phase.iloc[0]) for s in (104,107)]
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    pd.DataFrame(rows).to_csv(RESULT/'phase_pixels.csv',index=False,float_format='%.8g')
