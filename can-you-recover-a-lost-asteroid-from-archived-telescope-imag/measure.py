"""Fit a fixed-width Gaussian over a local background on matched differences."""
from subtract import difference, peaks, np, least_squares
from orbit import offset

def measure(h,products,pred,limit=4.0,minsig=5.0):
    sci,tmpl,diff,sn,w,x0,y0,sig,noise=products
    pts=peaks(h,products); xp,yp=w.all_world2pix([pred],0)[0]
    sep=np.hypot(pts[:,3]-xp,pts[:,4]-yp)*1.012
    candidates=np.where((pts[:,2]>=minsig)&(sep<=limit+.75))[0]
    if not len(candidates):return None
    j=candidates[np.argmin(sep[candidates])];_,_,peak,x,y=pts[j];x=int(x);y=int(y)
    yy,xx=np.mgrid[-4:5,-4:5]; z=diff[y-4:y+5,x-4:x+5]
    def error(p):
        dx,dy,amp,b=p
        return ((amp*np.exp(-((xx-dx)**2+(yy-dy)**2)/(2*sig**2))+b-z)/noise).ravel()
    if not np.isfinite(z).all():return None
    fit=least_squares(error,[0.,0.,max(1,z[4,4]),0.],bounds=([-1.25,-1.25,0,-np.inf],[1.25,1.25,np.inf,np.inf]),loss='soft_l1',f_scale=2)
    dx,dy,amp,b=fit.x; ra,dec=w.all_pix2world([[x+dx,y+dy]],0)[0]
    de,dn=offset([ra,dec],pred);err=np.hypot(de,dn)
    if err>limit:return None
    return dict(ff=h['filefracday'],jd=h['jd'],utc=h['obsdate'][:19],band=h['filtercode'],stn='I41',ra=float(ra),dec=float(dec),sn=float(peak),sigma=float(np.hypot(.15,sig/peak)),dE=float(de),dN=float(dn),err=float(err),peak_x=x,peak_y=y,amp=float(amp),rms_px=float(np.sqrt(np.mean(fit.fun**2))))
