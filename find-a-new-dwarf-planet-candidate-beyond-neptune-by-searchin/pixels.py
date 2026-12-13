"""Centroid single processed MegaCam exposures and tie to Gaia DR3."""
import warnings
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.spatial import cKDTree
from astropy.wcs import WCS,FITSFixedWarning
from astropy.io import fits
from sky import DATA,AS,norm,vec,lonlat,basis,unit,earth,tdb
from cfht import field,ids,fetch
from gaia import fetch_gaia

def project(rd,origin=field):
    v=vec(*np.asarray(rd).T)@basis(vec(*origin)).T
    return AS*v[:,:2]/v[:,2:]

def unproject(xy,origin=field):
    v=np.column_stack([xy/AS,np.ones(len(xy))])@basis(vec(*origin))
    return np.stack(lonlat(v),axis=-1)

def gaia_xy(g,t,origin=field):
    rr=vec(g.ra.values,g.dec.values)
    pm=g[['pmra','pmdec']].fillna(0).values
    b=basis(rr)[:,:2]
    dt=(t-57388.5)/365.25
    dr=np.einsum('ij,ijk->ik',pm,b)*dt
    dr-=earth(tdb(t))*g.parallax.fillna(0).values[:,None]
    v=unit(rr+dr/(1000*AS))@basis(vec(*origin)).T
    return AS*v[:,:2]/v[:,2:]

def mad(v,axis=None):
    return 1.4826*np.nanmedian(abs(v-np.nanmedian(v,axis=axis,keepdims=True)),axis=axis)

def extract(im,xp,yp,noise,s0=1.7,fix=False):
    """Gaussian PSF + constant background, unweighted least squares."""
    yy,xx=np.mgrid[-7:8,-7:8]
    u,v=xx.ravel()[None],yy.ravel()[None]
    vals=im[yp[:,None]+v,xp[:,None]+u].astype(float)
    sky=np.nanmedian(vals,axis=1)
    height=np.maximum(noise,vals[:,112]-sky)
    p=np.column_stack([sky,height,np.zeros((len(xp),2)),np.full(len(xp),s0)])
    for _ in range(9):
        a,h,x,y,s=p.T[:,:,None]
        d2=(u-x)**2+(v-y)**2
        f=np.exp(-.5*d2/s**2)
        model=a+h*f
        j=[np.ones_like(f),f,h*f*(u-x)/s**2,h*f*(v-y)/s**2]
        if not fix: j.append(h*f*d2/s**3)
        J=np.stack(j,axis=-1)
        A=J.swapaxes(1,2)@J+np.eye(J.shape[2])*1.e-8
        cov=np.linalg.inv(A)
        step=(cov@(J.swapaxes(1,2)@(vals-model)[:,:,None]))[:,:,0]
        p[:,:len(j)]+=step
        p[:,2:4]=np.clip(p[:,2:4],-3,3)
        p[:,4]=np.clip(p[:,4],.7,4.5)
        p[:,1]=p[:,1].clip(noise*.1)
    sig=mad(vals-model,axis=1)
    err=np.sqrt((cov[:,2,2]+cov[:,3,3])/2)*np.maximum(noise,sig)
    return pd.DataFrame(dict(x=xp+p[:,2],y=yp+p[:,3],s=p[:,4],peak=p[:,1],
                sn=p[:,1]/(np.sqrt(cov[:,1,1])*np.maximum(noise,sig)),err=err,
                flux=p[:,1]*2*np.pi*p[:,4]**2,sky=p[:,0],noise=sig))

def sources(im):
    sample=im[::5,::5]
    valid=sample[sample>1]
    bg=np.median(valid)
    noise=mad(valid)
    sm=gaussian_filter(np.nan_to_num(im-bg,nan=0.).clip(-5*noise,500*noise),1.7)
    yp,xp=np.nonzero((maximum_filter(sm,7)==sm)&(sm>3.5*noise/(2*np.sqrt(np.pi)*1.7)))
    ok=(xp>9)&(xp<im.shape[1]-10)&(yp>9)&(yp<im.shape[0]-10)
    xp,yp=xp[ok],yp[ok]
    d=pd.concat([extract(im,xp[i:i+500],yp[i:i+500],noise) for i in range(0,len(xp),500)],ignore_index=True)
    return d[(d.peak>0)&(d.sn>2.5)&(d.s>.8)&(d.s<4.45)&(d.sky>.5*bg)&(d.noise>noise*.5)].reset_index(drop=True)

def poly(xy,degree=2):
    x,y=xy.T/200
    return np.column_stack([x**k*y**(j-k) for j in range(degree+1) for k in range(j+1)])

def calibrate(xy,good,ref):
    """Find pointing offset, then iteratively fit low-order distortion."""
    tree=cKDTree(ref)
    d,i=tree.query(xy)
    dx=ref[i]-xy
    peaks=dx[good&(d<15)]
    counts=cKDTree(peaks).query_ball_point(peaks,1,return_length=True)
    off=peaks[counts.argmax()]
    u=xy+off
    for rad in [2.,1.,.5,.3,.2,.15,.13,.12]:
        d,i=tree.query(u)
        use=good&(d<rad)
        if use.sum()<15: raise ValueError(f'only {use.sum()} matches, initial offset {off}')
        mat=poly(xy)
        fit=np.linalg.lstsq(mat[use],ref[i[use]]-xy[use],rcond=None)[0]
        u=xy+mat@fit
    residual=u[use]-ref[i[use]]
    return u,fit,use,i,mad(residual,0)

def catalog(exp,ccd='ccd16',center=field,redo=False):
    path=DATA/f'{exp}_{ccd}.csv'
    if path.exists() and not redo: return pd.read_csv(path)
    with fits.open(fetch(exp)) as hd:
        h=hd[ccd]; hdr=h.header
        t=hdr['MJD-OBS']+hdr['EXPTIME']/172800
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(hdr,naxis=2)
        d=sources(h.data)
    xy=project(w.all_pix2world(d[['x','y']].values,0),center)
    g=fetch_gaia(*center)
    g=g[(g.ruwe<1.4)&(g.phot_g_mean_mag>13)].reset_index(drop=True)
    ref=gaia_xy(g,t,center)
    good=((d.sn>14)&(d.peak<35000)&(d.s>1.1)&(d.s<3)).values
    u,fit,use,i,rms=calibrate(xy,good,ref)
    d['east'],d['north']=u.T
    d['ra'],d['dec']=unproject(u,center).T
    d['mjd']=t
    d['exp']=exp
    d['gaia']=np.where(use,g.source_id.values[i],-1)
    d['zp']=g.phot_g_mean_mag.values[i]+2.5*np.log10(d.flux)
    d.loc[~use,'zp']=np.nan
    d['magG']=np.nanmedian(d.zp)-2.5*np.log10(d.flux)
    d['magElixir']=hdr['PHOT_C']+hdr['PHOT_K']*(hdr['AIRMASS']-1)-2.5*np.log10(d.flux/hdr['EXPTIME'])
    print(exp,len(d),'ties',use.sum(),'scatter mas',np.round(1000*rms,1),'PSF sigma',round(d.s[use].median(),2),'ZP',round(np.nanmedian(d.zp),2),flush=True)
    np.save(DATA/f'{exp}_{ccd}.npy',fit)
    d.to_csv(path,index=False)
    return d

if __name__=='__main__':
    for exp in ids: catalog(exp,redo=True)
