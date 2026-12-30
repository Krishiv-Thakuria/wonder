"""Locate long dips with TESS difference images and Gaia neighbors."""
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares
from fields_irsa import catalogs
from reextract import selected
from field import pixels,target
from controls import RESULT,plt,INK,TEAL,ORANGE
from common import O

EXAMPLES=[872529354,22868366,163648025,60040774]


def locate(dif):
    # A simple symmetric profile serves only to measure approximate positions.
    yy,xx=np.indices(dif.shape)
    smooth=gaussian_filter(dif,.7)
    y,x=np.unravel_index(smooth.argmax(),dif.shape)
    patch=(xx-x)**2+(yy-y)**2<=2.8**2
    def fun(z):
        a,b,w,h,c=z
        return (h*np.exp(-.5*((xx-a)**2+(yy-b)**2)/w**2)+c-dif)[patch]
    z=least_squares(fun,[x,y,.7,dif[y,x],0],bounds=([x-1.5,y-1.5,.3,0,-100],[x+1.5,y+1.5,1.6,1000,100])).x
    return z


def check(r,catalog):
    row=target(r.tic,r.sector)
    with fits.open(pixels(row)) as h:
        m=h[2].data.astype(int)
        ap=(m&2)>0
        w=WCS(h[2].header,naxis=2)
        d=h[1].data
        t=d['TIME'].astype(float)
        good=(d['QUALITY']==0)&np.isfinite(t)
        flux=d['FLUX'].astype(float)
        # Wider wings for broad stellar eclipses than for event scoring.
        tc=r.btjd
        inside=good&(abs(t-tc)<r.k/1440)
        hours={872529354:(5.,7.),22868366:(3.,5.),163648025:(3.,5.),60040774:(.25,.75)}
        lo,hi=hours[r.tic]
        outside=good&(abs(t-tc)*24>=lo)&(abs(t-tc)*24<hi)
        ref=np.nanmean(flux[outside],axis=0)
        diff=ref-np.nanmean(flux[inside],axis=0)
        diff-=np.nanmedian(diff)
        x,y,width,height,c=locate(diff)
        ra,dec=w.pixel_to_world_values(x,y)
        a=catalog[catalog.xrow_01==r.tic].copy()
        years=2000+(tc+5455)/365.25-2016
        rx=a.ra+years*a.pmra.fillna(0)/3.6e6/np.cos(np.deg2rad(a.dec))
        ry=a.dec+years*a.pmdec.fillna(0)/3.6e6
        a['x'],a['y']=w.world_to_pixel_values(rx.to_numpy(),ry.to_numpy())
        a['distance']=np.hypot(a.x-x,a.y-y)
        wd=a[a.source_id==row.GaiaEDR3].iloc[0]
        q=a.nsmallest(5,'distance')
        print(r.tic,'core',x,y,width,'WD',wd.x,wd.y,wd.distance,'total',diff[ap].sum(),'sky',ra,dec)
        print(q[['source_id','x','y','distance','phot_g_mean_mag','phot_variable_flag']].round(3).to_string(index=False))
        return diff,ap,x,y,width,a,wd,ref,t,flux,good


if __name__=='__main__':
    c=catalogs()
    for r in selected().itertuples():
        if r.tic in EXAMPLES:check(r,c)
