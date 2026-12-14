"""Verify the two i exposures close to the detector edge in March 2021.

Approach each strip parallel to its edge. Estimate the PSF and Gaia transform
using an interior reference point. Never extrapolate the image across a gap.
"""
from sky import DATA,norm
from follow import orbit
from direct import get
from decam_measure import measure
from pixels import unproject,project,mad
from types import SimpleNamespace
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from astropy.wcs import WCS,FITSFixedWarning
from astropy.io import fits
import numpy as np,pandas as pd,warnings

def check(f,exp,chip):
    name,band,start,exposure,dest=get(exp,chip)
    t=start+exposure/172800.
    rd,cov,_=f.predict(np.array([t]),'W84')
    p=rd[0]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(fits.getheader(dest),naxis=2)
    raw=w.all_world2pix([p],0,quiet=True)[0]
    inset=w.all_pix2world([np.clip(raw,[100,100],[1945,3993])],0)[0]
    r=SimpleNamespace(id=name,mjd=t,band=band,exposure=exposure,pred_ra=inset[0],pred_dec=inset[1])
    fr=measure(r,return_frame=True,filename=dest)
    delta=project(rd,inset)[0]
    xy=fr.pix(delta[None])[0]
    im=fr.im
    axis=np.argmin(np.array(im.shape[::-1])-1-xy)  # 0: high x, 1: high y
    center=np.rint(xy).astype(int)
    w,h=im.shape[::-1]
    # Remove the changing median bias near the detector boundary using
    # the surrounding 400 pixels along the parallel direction.
    x,y=center
    parallel=np.arange(-200,201)
    parallel=parallel[abs(parallel)>16]
    if axis==0:
        good=y+parallel
        good=good[(good>=0)&(good<h)]
        im=im-np.median(im[good,:],axis=0)
    else:
        good=x+parallel
        good=good[(good>=0)&(good<w)]
        im=im-np.median(im[:,good],axis=1)[:,None]
    Y,X=np.mgrid[-8:9,-8:9].reshape(2,-1)
    keep=(x+X>=0)&(y+Y>=0)&(x+X<w)&(y+Y<h)
    # Last nine columns of S29 have a strong bias discontinuity.
    if chip=='S29':keep&=(x+X<w-9)
    X,Y=X[keep],Y[keep]
    Q=np.linalg.qr(np.column_stack([np.ones(len(X)),X,Y]))[0]
    def filt(a):return a-Q@(Q.T@a)
    def kernel(offset):
        u,v=fr.pix((delta+offset)[None])[0]
        return filt(map_coordinates(fr.pspline,[Y+y-v+fr.n,X+x-u+fr.n],prefilter=False))
    trial=np.arange(-650,651,5)
    trial=np.r_[0,trial[abs(trial)>15]]
    tx=x+(axis==1)*trial
    ty=y+(axis==0)*trial
    ok=(tx>10)&(ty>10)&(tx<w-10)&(ty<h-10)
    if not ok[0]:raise ValueError('too close to edge')
    cuts=im[ty[ok,None]+Y,tx[ok,None]+X]
    k=kernel(np.zeros(2))
    flux=cuts@k/(k@k)
    sn=(flux-np.median(flux[1:]))/mad(flux[1:])
    sky=mad(cuts[1:].ravel())
    def res(offset):
        k=kernel(offset)
        return (filt(cuts[0])-max(0.,k@cuts[0]/(k@k))*k)/sky
    opt=least_squares(res,np.zeros(2),bounds=(-.9,.9))
    err=np.full(2,np.nan)
    if np.linalg.matrix_rank(opt.jac)==2:err=np.sqrt(np.diag(np.linalg.inv(opt.jac.T@opt.jac)))
    pos=unproject((delta+opt.x)[None],inset)[0]
    ans=dict(exp=exp,chip=chip,mjd=t,ra=pos[0],dec=pos[1],pred_ra=p[0],pred_dec=p[1],
             x=xy[0],y=xy[1],nstar=fr.nstar,sn=sn[0],higher=int(sum(sn[1:]>=sn[0])),n=len(sn)-1,
             east=opt.x[0],north=opt.x[1],err_e=err[0],err_n=err[1],chi=2*opt.cost/(len(k)-6),
             offset=norm(opt.x),sigmax=np.sqrt(np.linalg.eigvalsh(cov).max()))
    print(pd.Series(ans).to_string(),flush=True)
    return ans

if __name__=='__main__':
    f=orbit()
    d=pd.DataFrame([check(f,exp,chip) for exp,chip in [(970982,'N23'),(970983,'S29')]])
    d.to_csv(DATA/'edge.csv',index=False)
