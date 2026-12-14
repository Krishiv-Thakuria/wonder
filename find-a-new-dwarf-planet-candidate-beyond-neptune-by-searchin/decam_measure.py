"""Measure DECam chips at fixed predictions before any added data are fit."""
import json,warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from scipy.spatial import cKDTree
from sky import DATA,norm
from pixels import sources,calibrate,gaia_xy,project,unproject
from gaia import fetch_gaia
from forced import Frame,combine
from decam import subset

def measure(r,return_frame=False,filename=None):
    radius=720 if filename is None else 1450
    if filename is None: filename=DATA/(r.id+'.target.fits')
    hd=fits.open(filename)
    h=hd[0]
    hdr=h.header
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(hdr,naxis=2)
    pred=[r.pred_ra,r.pred_dec]
    x,y=w.all_world2pix([pred],0,quiet=True)[0]
    t=r.mjd # dateobs_center in archive metadata, mid-exposure
    print('DECam',r.id,hdr.get('EXTNAME'),r.exposure,r.band,round(x),round(y),flush=True)
    # Operate on a local field, preserving the full-frame WCS and pixel origin.
    if min(x,y,h.shape[1]-x,h.shape[0]-y)<25:
        hd.close()
        raise ValueError('edge or off detector')
    a,b=max(0,int(x)-radius),max(0,int(y)-radius)
    raw=h.data.astype(float)
    off=raw==0
    raw[~np.isfinite(raw)]=0
    im=raw[b:int(y)+radius,a:int(x)+radius]
    floor=1000-np.median(im)
    h.data=(raw+floor).astype('f4')
    h.data[off]=0
    d=sources(h.data[b:int(y)+radius,a:int(x)+radius])
    d.x+=a
    d.y+=b
    g=fetch_gaia(*np.round(pred,3),.085 if radius==720 else .155)
    g=g[(g.ruwe<1.4)&(g.phot_g_mean_mag>13)].reset_index(drop=True)
    ref=gaia_xy(g,t,pred)
    xy=project(w.all_pix2world(d[['x','y']].values,0),pred)
    good=((d.sn>14)&(d.peak<25000)&(d.s>.9)&(d.s<3.5)).values
    u,fit,use,i,rms=calibrate(xy,good,ref)
    d['east'],d['north']=u.T
    d['gaia']=np.where(use,g.source_id.values[i],-1)
    fr=Frame(h,d,fit,pred,pred)
    if return_frame:
        hd.close()
        return fr
    flux,err,sn=fr.measure(np.zeros(2))
    xy=np.mgrid[-12:13,-12:13].reshape(2,-1).T*3.
    xy=xy[norm(xy)>4]
    samples=fr.null(xy)
    try: delta,cov=combine([fr])
    except np.linalg.LinAlgError:
        # The centroid of a non-positive fit may be undefined. Keep the
        # signed forced flux and do not give it an astrometric position.
        delta,cov=np.full(2,np.nan),np.full((2,2),np.nan)
    rd=unproject(delta[None],pred)[0]
    print('ties',use.sum(),'scatter',rms.round(4),'PSF stars',fr.nstar,'S/N',round(sn,2),'offset',delta.round(3),'error',np.sqrt(np.diag(cov)).round(3))
    print('nearest peaks',d.iloc[np.argsort(norm(u))[:2]][['east','north','s','sn']].round(3).to_numpy())
    ans=dict(id=r.id,band=r.band,chip=hdr.get('EXTNAME'),mjd=t,pred_ra=r.pred_ra,pred_dec=r.pred_dec,
             x=fr.x,y=fr.y,ngaia=int(use.sum()),rms_x=rms[0],rms_y=rms[1],nstar=fr.nstar,
             flux=flux,flux_err=err,sn=sn,controls=int(np.isfinite(samples).sum()),exceed=int((samples>=sn).sum()),
             east=delta[0],north=delta[1],err_e=np.sqrt(cov[0,0]),err_n=np.sqrt(cov[1,1]),
             ra=rd[0],dec=rd[1],offset=norm(delta),sigmax=r.sigmax)
    hd.close()
    return ans

def run():
    found=[]
    for r in subset().itertuples():
        dst=DATA/(r.id+'.measurement.json')
        if dst.exists(): found.append(json.loads(dst.read_text()))
        elif (DATA/(r.id+'.target.fits')).exists():
            try:
                result=measure(r)
                dst.write_text(json.dumps(result,indent=2))
                found.append(result)
            except Exception as e:
                print('unmeasured',repr(e))
    if found:
        df=pd.DataFrame(found)
        df.to_csv(DATA/'measurements.csv',index=False)
        print(df[['id','chip','mjd','sn','east','north','offset','sigmax','exceed']].round(3).to_string(index=False))

if __name__=='__main__': run()
