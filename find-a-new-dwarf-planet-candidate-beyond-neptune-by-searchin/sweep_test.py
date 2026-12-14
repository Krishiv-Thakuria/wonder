"""Test observed flux along the nominal path and its broadest uncertainty mode."""
from sky import DATA,AS,norm,basis,tdb,observer,lonlat
from pixels import mad,unproject
from legacy import frames
from sweep import setup
from second_stack import mode
import numpy as np,pandas as pd,warnings
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
from scipy.interpolate import CubicSpline
from astropy.wcs import WCS,FITSFixedWarning

def profile(f,times,grid):
    # Use the dominant mode near the farthest held-out epoch.
    k=abs(times-f.epoch).argmax()
    obs=observer(times,'W84')
    t=tdb(times)
    u,du,_=f.evaluate(f.state,t,obs)
    ref=basis(u)
    J=AS*ref[k,:2]@du[k]
    v,V=np.linalg.eigh(J@f.cov@J.T)
    axis=f.cov@J.T@V[:,-1]/np.sqrt(v[-1])
    if axis@mode(f)<0:axis=-axis
    nodes=np.linspace(-3,3,13)
    xy=[]
    for x in nodes:
        w,_,_=f.evaluate(f.state+x*axis,t,obs)
        d=np.einsum('nij,nj->ni',ref,w)
        xy.append(AS*d[:,:2]/d[:,2:])
    return np.stack(lonlat(u),axis=-1),CubicSpline(nodes,np.array(xy))(grid).transpose(1,0,2),axis

def test(label):
    path=DATA/('hits-'+label+'.csv')
    if not path.exists():return
    f,_=setup(label)
    d=pd.read_csv(path).drop_duplicates('exp')
    grid=np.linspace(-3.,3.,241)
    pos,steps,axis=profile(f,d.mjd.values,grid)
    off=np.mgrid[-8:9,-8:9].reshape(2,-1).T*1.25
    off=np.vstack([[0,0],off[norm(off)>=3.]])
    samples=[]
    used=[]
    for j,(row,rd,shift) in enumerate(zip(d.itertuples(),pos,steps)):
        p=DATA/'legacy'/(row.tag+'.tgz')
        r,h,img,psf=next(a for a in frames(p) if a[0]['expnum']==row.exp)
        if psf is None: continue
        c=psf.shape[0]//2
        kernel=psf[c-9:c+10,c-9:c+10]
        y,x=np.mgrid[-9:10,-9:10]
        plane=np.linalg.qr(np.column_stack([np.ones(x.size),x.ravel(),y.ravel()]))[0]
        k=kernel.ravel()
        k=k-plane@(plane.T@k)
        k=(k/(k@k)).reshape(kernel.shape)
        flux=fftconvolve(np.nan_to_num(img),k[::-1,::-1],mode='same')
        valid=flux[10:-10,10:-10]
        scatter=mad(valid)
        if scatter<=0:continue
        im=(flux-np.median(valid))/scatter
        im[:10]=im[-10:]=np.nan
        im[:,:10]=im[:,-10:]=np.nan
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        p0,px,py=w.all_world2pix(unproject(np.array([[0.,0.],[1.,0.],[0.,1.]]),rd),0)
        xy=(off[:,None,:]+shift).reshape(-1,2)@np.array([px-p0,py-p0])+p0
        z=map_coordinates(im,xy.T[::-1],order=1,cval=np.nan).reshape(len(off),len(grid))
        if not np.isfinite(z[0,len(grid)//2]):continue
        samples.append(z)
        used.append(j)
    if not used:return
    d=d.iloc[used]
    a=np.clip(np.asarray(samples),-4,4)
    mag=np.array([{'g':24.2,'r':23.4,'i':23.,'z':22.9,'Y':22.9}.get(b,23.4) for b in d.band])
    weights=np.clip(10**(.4*(d.cal.values-mag))/d.err.values,.1,8.)
    print(label,'observations',len(a),'nights',len(np.unique(d.mjd.values.astype(int))))
    for delta in [0,140]:
        keep=(d.gap.values>delta)
        if not keep.any():continue
        w=weights[keep,None,None]
        b=a[keep]
        valid=np.isfinite(b)
        val=np.nansum(b*w,axis=0)/np.maximum(.01,np.sqrt(np.sum((valid*w)**2,axis=0)))
        val=(val-np.median(val[1:],axis=0))/np.maximum(.2,mad(val[1:],axis=0))
        center=len(grid)//2
        peak=val[0].argmax()
        print('gap',delta,'frames',keep.sum(),'nominal',round(val[0,center],3),'as high',sum(val[1:,center]>=val[0,center]),
              'best',round(val[0,peak],3),'at',grid[peak],'as high',sum(val[1:].max(axis=1)>=val[0,peak]),'of',len(off)-1,
              'frames at max',valid[:,0,peak].sum())
        if delta==140:
            d=d.copy()
            d['fixed']=a[:,0,center]
            d['best']=a[:,0,peak]
            print(d[keep][['exp','mjd','band','sigma','fixed','best']].round(3).to_string(index=False))
            np.savez(DATA/('sweep-profile-'+label+'.npz'),grid=grid,signal=val,axis=axis)
if __name__=='__main__':
    for label in ['d54','gct','rl']:test(label)
