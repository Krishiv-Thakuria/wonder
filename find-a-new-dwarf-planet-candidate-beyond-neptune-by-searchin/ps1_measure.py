"""Evaluate a single frozen orbit and its main covariance axis on PS1 warps.
All offsets and trials use identical filters. No selection of positive nights.
"""
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.signal import fftconvolve
import numpy as np,pandas as pd,warnings
from sky import DATA,AS,vec,basis,observer,tdb
from pixels import mad,unproject
from ps1 import model

def trajectory(times):
    f=model()
    cp=np.load(DATA/'cfht23.npz')
    q=np.r_[float(cp['t']),55400.,times]
    t=tdb(q)
    v,du,_=f.evaluate(f.state,t,observer(q,np.array(['T14','F51']+['F51']*len(times))))
    J=AS*np.einsum('nij,njk->nik',basis(v)[:,:2],du)
    # Condition only on the independent CFHT 2023 combined position. Use
    # the same observer and weights as the frozen fit for its prediction.
    K=f.cov@J[0].T@np.linalg.inv(J[0]@f.cov@J[0].T+np.eye(2)*.10**2)
    dx=K@cp['delta']
    C=f.cov-K@J[0]@f.cov
    val,axes=np.linalg.eigh(J[1]@C@J[1].T)
    direction=C@J[1].T@axes[:,-1]/np.sqrt(val[-1])
    from sky import lonlat
    return np.stack(lonlat(v[2:]),axis=1),J[2:]@dx,J[2:]@direction

def filtered(image,sig):
    """PSF-like Gaussian core minus local background. Normalize response to flux."""
    im=image.astype(float)
    valid=np.isfinite(im)
    if valid.mean()<.15:return None
    y,x=np.mgrid[-18:19,-18:19]
    p=np.exp(-.5*(x*x+y*y)/sig**2)
    p/=p.sum()
    b=np.exp(-.5*(x*x+y*y)/(3*sig)**2)
    b/=b.sum()
    k=p-b
    k/=np.sum(k*p)
    im-=np.nanmedian(im)
    flux=fftconvolve(np.nan_to_num(im,nan=0),k,mode='same')
    good=gaussian_filter(valid.astype(float),sig)>.97
    good[:17]=good[-17:]=False
    good[:,:17]=good[:,-17:]=False
    if good.sum()<3000:return None
    sigma=mad(flux[good])
    if not np.isfinite(sigma) or sigma<=0:return None
    return (flux-np.median(flux[good]))/sigma,good,sigma

def measure():
    df=pd.read_csv(DATA/'ps1.csv')
    records=[]
    for row in df.itertuples():
        p=DATA/row.shortname
        if not p.exists():continue
        h=fits.getheader(p)
        t=Time(h['MJD-OBS'],format='mjd',scale=h['TIMESYS'].lower()).utc.mjd+h['EXPTIME']/172800
        if abs(t-row.mjd)>.002:raise ValueError((p,t,row.mjd))
        records.append((row,t,h))
    rd,base,slope=trajectory([q[1] for q in records])
    grid=np.arange(-3.,3.001,.125)
    offsets=np.mgrid[-10:11,-10:11].reshape(2,-1).T*2.5
    offsets=np.vstack([[0,0],offsets[np.linalg.norm(offsets,axis=1)>5]])
    scores=[]
    stats=[]
    for (r,t,h),pos,shift,axis in zip(records,rd,base,slope):
        data=fits.getdata(DATA/r.shortname)
        sig=np.clip(h.get('CHIP.SEEING',5)/2.355,1.25,4.)
        out=filtered(data,sig)
        if out is None:continue
        field,good,noise=out
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        xy=offsets[:,None,:]+grid[None,:,None]*axis+shift
        coords=w.all_world2pix(unproject(xy.reshape(-1,2),pos),0).T[::-1]
        z=map_coordinates(field,coords,order=1)
        z[map_coordinates(good.astype(float),coords,order=1)<.999]=np.nan
        Z=z.reshape(len(offsets),len(grid))
        mag={'g':24.05,'r':23.28,'i':23.,'z':22.9,'y':22.85}[r.filter]
        expected=10**(.4*(h['FPA.ZP']-mag))*h['EXPTIME']/noise
        if not 0<expected<15:continue
        stats.append(dict(mjd=t,night=int(t),band=r.filter,x_shift=shift[0],y_shift=shift[1],
                       dx=axis[0],dy=axis[1],weight=expected,noise=noise,sig=sig))
        scores.append(Z)
    stats=pd.DataFrame(stats)
    # Limit the influence of positive sources or detector artifacts. Offset
    # controls use the same sky shifts through all epochs, preserving overlap.
    z=np.clip(np.asarray(scores),-4.,4.)
    w=stats.weight.values
    def stack(keep):
        den=np.sqrt(np.sum((np.isfinite(z[keep])*w[keep,None,None])**2,axis=0))
        return np.nansum(z[keep]*w[keep,None,None],axis=0)/np.maximum(.0001,den)
    main=stack(w>0)
    mu=np.median(main[1:],axis=0)
    sig=mad(main[1:],axis=0)
    stat=(main-mu)/sig
    i0=np.argmin(abs(grid))
    best=stat[0].argmax()
    print('records, filtered, useful at nominal, nights',len(records),len(stats),np.isfinite(z[:,0,i0]).sum(),stats.night.nunique())
    print('nominal, max robust score, optimum sigma, controls >= max',stat[0,i0],stat[0,best],grid[best],sum(stat[1:].max(axis=1)>=stat[0,best]),'/',len(stat)-1)
    stats['nominal']=z[:,0,i0]
    stats['best']=z[:,0,best]
    for k in range(2010,2015):
        use=Time(stats.mjd.values,format='mjd').datetime
        use=np.array([x.year==k for x in use])
        if use.any():
            b=stack(use)
            print(k,'usable',np.isfinite(stats.nominal[use]).sum(),'stack fixed, best',b[0,i0],b[0,best])
    print(stats.groupby('band').agg({'nominal':['count','mean'],'weight':'mean'}))
    stats.to_csv(DATA/'ps1-measure.csv',index=False)
    np.savez(DATA/'ps1-scores.npz',grid=grid,offsets=offsets,stats=stat,signal=z)
if __name__=='__main__': measure()
