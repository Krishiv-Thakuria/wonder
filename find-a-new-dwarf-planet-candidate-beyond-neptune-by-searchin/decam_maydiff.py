"""Test the three published May forecasts by local PSF matching and image subtraction."""
from decam_mayref import forecast,directory
from decam_maycut import fits,WCS,warnings,FITSFixedWarning
from decam_pansearch import sample,unproject
from pixels import mad
import argparse,numpy as np,pandas as pd
from pathlib import Path
from types import SimpleNamespace
from scipy.ndimage import map_coordinates,gaussian_filter,minimum_filter
from scipy.signal import fftconvolve
labels=['short','long','peak']
def chips(num,folder):
    if num==0:
        q,h=fits.getdata(folder/'ps1-r0.fits',header=True)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        yield SimpleNamespace(im=q.astype(float),w=w,offset=np.zeros(2),name='PS1')
        return
    with np.load(folder/f'{num}.npz') as images:
        for r in pd.read_csv(folder/f'{num}.csv').itertuples():
            w=WCS(fits.Header.fromstring(r.wcs,sep='\n'),naxis=2)
            yield SimpleNamespace(im=images[r.chip].astype(float),w=w,offset=np.array([r.x,r.y]),name=r.chip)
def warp(s,refs):
    y,x=np.indices(s.im.shape)
    rd=s.w.all_pix2world(np.c_[x.ravel(),y.ravel()]+s.offset,0)
    a=np.full(x.size,np.nan)
    for r in refs:
        xy=r.w.all_world2pix(rd,0,quiet=True)-r.offset
        valid=minimum_filter(np.isfinite(r.im).astype(float),size=6)
        ok=map_coordinates(valid,xy.T[::-1],order=1)>.998
        a[ok]=map_coordinates(np.where(np.isfinite(r.im),r.im,0.),xy[ok].T[::-1],order=3)
    return a.reshape(x.shape)
def pixels(s,rd):
    return s.w.all_world2pix(rd,0,quiet=True)-s.offset
def response(s,tmpl,width,locations):
    y,x=np.indices(s.im.shape)
    keep=np.ones(x.shape,dtype=bool)
    for p in locations:
        keep&=(x-p[0])**2+(y-p[1])**2>28**2
    good=minimum_filter((np.isfinite(tmpl)&np.isfinite(s.im)&(s.im!=0)).astype('u1'),size=11,mode='constant')>0
    keep&=good
    if keep.sum()<4100:return
    tr=np.nanmedian(tmpl[keep])
    sr=np.nanmedian(s.im[keep])
    scale=mad(tmpl[keep]);size=mad(s.im[keep])
    z=(s.im-sr)/size
    u=(tmpl-tr)/scale
    xn=x/s.im.shape[1]-.5
    yn=y/s.im.shape[0]-.5
    idx=np.flatnonzero(keep&(abs(z)<90.)&(abs(u)<90.))
    rng=np.random.default_rng(9548)
    if len(idx)>50000:idx=rng.choice(idx,50000,replace=False)
    i,j=np.unravel_index(idx,x.shape)
    radius=4
    widthk=2*radius+1
    span=np.arange(-radius,radius+1)
    b=np.column_stack([u[i+t,j+h] for t in span for h in span]+[np.ones(len(i)),xn[i,j],yn[i,j]])
    a=z[i,j]
    weights=np.ones(len(a))
    for _ in range(6):
        g=b.T@(weights[:,None]*b)
        beta=np.linalg.solve(g+.012*len(b)*np.eye(len(g)),b.T@(a*weights))
        res=a-b@beta
        weights=np.minimum(1,2.7*mad(res)/np.maximum(.0001,abs(res)))**2
    kernel=beta[:-3].reshape((widthk,widthk))[::-1,::-1]
    fitted=fftconvolve(np.nan_to_num(u),kernel,mode='same')+beta[-3]+xn*beta[-2]+yn*beta[-1]
    residual=np.where(good,(z-fitted)*size,0.)
    # Compact matched filter. Subtract constant background on the
    # same support to avoid importing wings from distant saturated stars.
    radius=int(np.ceil(3.5*width))
    v,h=np.mgrid[-radius:radius+1,-radius:radius+1]
    dist=(h*h+v*v)/width**2
    psf=np.exp(-dist/2.)
    psf/=psf.sum()
    window=dist<3.5**2
    weight=np.where(window,psf-psf[window].mean(),0.)
    weight/=np.sum(weight*psf)
    valid=minimum_filter(good.astype('u1'),footprint=window,mode='constant')>0
    # The broad background estimate is retained to diagnose bright-star residuals.
    broad=gaussian_filter(residual,width)-gaussian_filter(residual,4.*width)
    wide=gaussian_filter(good.astype(float),width)>.999
    broad=(broad-np.median(broad[wide&keep]))/mad(broad[wide&keep])
    h=fftconvolve(residual,weight,mode='same')
    noise=mad(h[valid&keep])
    score=(h-np.median(h[valid&keep]))/noise
    return SimpleNamespace(score=score,valid=valid,noise=noise,weight=weight,psf=psf,broad=broad,ksum=kernel.sum(),ratio=kernel.sum()*size/scale,
                           im=residual,reference=fitted*size,width=width)
def shifts():
    rng=np.random.default_rng(32517)
    n=4096
    ang=rng.uniform(0,np.pi*2,n)
    return np.r_[np.zeros((1,2)),rng.uniform(4,22,(n,1))*np.column_stack([np.cos(ang),np.sin(ang)])]
def stats(values):
    ok=np.isfinite(values)
    if not ok[0]:return dict(score=np.nan,above=-1,controls=sum(ok))
    return dict(score=values[0],above=sum(values[1:]>=values[0]),controls=sum(ok)-1)
def test(nums,ref=0,folder=directory):
    table=forecast().set_index('expnum')
    plan=pd.read_csv(folder/'plan.csv').set_index('expnum')
    refs=list(chips(ref,folder))
    v=shifts()
    rows=[];each={k:[] for k in labels}
    for num in nums:
        if not (folder/f'{num}.npz').exists():continue
        t=plan.loc[num]
        q=table.loc[num]
        assert abs(t.mid-q.mid)<1e-6
        coords=np.array([[q[k+'ra'],q[k+'dec']] for k in labels])
        for s in chips(num,folder):
            loc=pixels(s,coords)
            width=t.fwhm/.263/2.355
            tmpl=warp(s,refs)
            r=response(s,tmpl,width,loc)
            if r is None:continue
            print(num,s.name,'width scale sum noise valid',np.round([width,r.ratio,r.ksum,r.noise,r.valid.mean()],3),flush=True)
            for label,rd,pos in zip(labels,coords,loc):
                points=pixels(s,unproject(v,rd))
                values=sample(r,points)
                if np.isfinite(values[0]):each[label].append(values)
                rows.append(dict(num=num,chip=s.name,label=label,x=pos[0],y=pos[1],ksum=r.ksum,noise=r.noise,**stats(values)))
    for label,seq in each.items():
        if len(seq)<2:continue
        combined=np.clip(np.column_stack(seq),-4.,4.).sum(axis=1)/np.sqrt(len(seq))
        rows.append(dict(num=-len(seq),chip='joint',label=label,**stats(combined)))
    result=pd.DataFrame(rows)
    print(result.round(4).to_string(index=False))
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--ref',type=int,default=0)
    p.add_argument('--folder',type=Path,default=directory)
    args=p.parse_args()
    test(forecast().expnum,args.ref,args.folder)
