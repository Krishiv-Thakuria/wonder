"""Same-skycell reference subtraction for the Pan-STARRS1 path test."""
from decam_panpix import *
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from pixels import mad
import warnings
from scipy.ndimage import gaussian_filter,minimum_filter,map_coordinates
from scipy.signal import fftconvolve
def read(r,folder):
    im,h=fits.getdata(folder/(r.key+'.gz'),header=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(h,naxis=2)
    utc=Time(h['MJD-OBS'],format='mjd',scale=h['TIMESYS'].lower()).utc.mjd
    assert abs(utc-r.mjd)<.001
    sig=np.clip(h.get('CHIP.SEEING',4)/2.355,1.05,4.)
    val=h['EXPTIME']*10**(.4*(h.get('FPA.ZP',24.5)-22.5))
    return SimpleNamespace(w=w,im=im.astype(float),t=utc+h['EXPTIME']/172800.,width=sig,scale=val,r=r)
def template(ref,im):
    # Require grid registration at the center and corners before combining.
    a=im.im
    centers=np.array([[5,5],[a.shape[1]-6,5],[5,a.shape[0]-6],[a.shape[1]/2,a.shape[0]/2]])
    src=im.w.all_pix2world(centers,0)
    x=[]
    for r in ref:
        if r.im.shape!=a.shape or np.isfinite(r.im).mean()<.12:continue
        if np.max(abs(r.w.all_world2pix(src,0)-centers))>.05:continue
        x.append((r.im-np.nanmedian(r.im))*im.scale/r.scale)
    if not x:return
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        return np.nanmedian(x,axis=0)
def difference(s,ref):
    a=s.im
    if np.isfinite(a).mean()<.08:return
    t=template(ref,s)
    if t is None:return
    center=a-np.nanmedian(a)
    good=minimum_filter((np.isfinite(center)&np.isfinite(t)).astype('u1'),size=9,mode='constant')>0
    y,x=np.indices(a.shape,dtype=float)
    y=(y/a.shape[0]-.5)*2
    x=(x/a.shape[1]-.5)*2
    # Fit a regularized convolution kernel outside the search window.
    use=good&((abs(x)>.42)|(abs(y)>.42))
    scale=mad(a[good]) if good.any() else np.nan
    if not np.isfinite(scale) or scale<=0 or use.sum()<2600:return
    use&=(abs(center)<70*scale)&(abs(t)<70*scale)
    iy,ix=np.nonzero(use)
    if len(iy)<1500:return
    sl=np.linspace(0,len(iy)-1,min(33000,len(iy))).astype(int)
    iy,ix=iy[sl],ix[sl]
    kernel=3
    shifts=[(i,j) for i in range(-kernel,kernel+1) for j in range(-kernel,kernel+1)]
    b=np.column_stack([t[iy+i,ix+j]/scale for i,j in shifts]+[np.ones(len(iy)),x[iy,ix],y[iy,ix]])
    z=center[iy,ix]/scale
    w=np.ones(len(z))
    for _ in range(4):
        cov=b.T@(w[:,None]*b)
        beta=np.linalg.solve(cov+np.eye(len(cov))*(.06*len(w)),b.T@(w*z))
        err=z-b@beta
        w=np.minimum(1,3*mad(err)/np.maximum(1.e-6,abs(err)))
    filt=beta[:-3].reshape((7,7))[::-1,::-1]
    model=fftconvolve(np.nan_to_num(t,nan=0.),filt,mode='same')+scale*(beta[-3]+x*beta[-2]+y*beta[-1])
    diff=np.where(good,center-model,0)
    sig=s.width
    ok=gaussian_filter(good.astype(float),sig)>.985
    if ok.sum()<2000:return
    v=gaussian_filter(diff,sig)-gaussian_filter(diff,3.5*sig)
    sigma=mad(v[ok])
    if not np.isfinite(sigma) or sigma<=0:return
    v=(v-np.median(v[ok]))/sigma
    gain=(1./2-1./(1+3.5**2))/(2*np.pi*sig**2)
    return SimpleNamespace(w=s.w,t=s.t,r=s.r,score=v,valid=ok,width=sig,nref=len(ref),ksum=filt.sum(),
            expected=s.scale*gain/sigma,noise=sigma)
def images(directory,days=(56486,56488),show=True,plan="pan-plan.csv"):
    d=pd.read_csv(directory/plan)
    for (day,band,sub),q in d[d.day.isin(days)].groupby(['day','band','sub']):
        folder=directory/'cuts'
        data=[read(r,folder) for r in q.itertuples() if (folder/(r.key+'.gz')).exists()]
        ref=[s for s in data if s.r.kind=='reference']
        for r in data:
            if r.r.kind!='science' or not ref:continue
            a=difference(r,ref)
            if a is not None:
                if show:print(r.r.key[-27:],len(ref),'width noise coverage center ksum expected',
                    np.round([a.width,a.noise,a.valid.mean(),a.valid[a.valid.shape[0]//2,a.valid.shape[1]//2],a.ksum,a.expected],3),flush=True)
                yield a
if __name__=='__main__':print('usable',len(list(images(where))))
