"""Remove static structure and correlated fluctuations in TESSCut sectors."""
from tess_path import *
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
from scipy.linalg import eigh
import warnings

sizes={'Eris':(80,80),'2022 TW58':(92,86),'2017 HT119':(82,40),'Sedna':(78,38)}


def frame(header):
    w=WCS(naxis=2)
    w.wcs.crpix=[header[f'{i}CRPX5'] for i in [1,2]]
    w.wcs.crval=[header[f'{i}CRVL5'] for i in [1,2]]
    w.wcs.ctype=[header[f'{i}CTYP5'] for i in [1,2]]
    w.wcs.cdelt=[header[f'{i}CDLT5'] for i in [1,2]]
    w.wcs.pc=[[header[f'{i}{j}PC5'] for j in [1,2]] for i in [1,2]]
    return w


def source(name):
    a,b,s=point(name)
    raw=cut(a,b,s,*sizes[name])
    sha=hashlib.sha256(raw).hexdigest()
    with fits.open(io.BytesIO(raw),memmap=False) as hd:
        assert hd[0].header['SECTOR']==s
        head=hd[1].header
        w=frame(head)
        z=hd[1].data
        mjd=z['TIME']+head['BJDREFI']+head['BJDREFF']-2400000.5
        # Undo the supplied barycentric timing correction at the cutout.
        mjd-=np.nan_to_num(z['TIMECORR'])
        ok=np.isfinite(mjd)&(z['QUALITY']==0)
        flux=np.array(z['FLUX'][ok],dtype='f4')
        print('sha',sha,'frames',len(z),'quality zero',ok.sum(),'shape',flux.shape,flush=True)
    return mjd[ok],flux,w,sha


def mad(a,axis):
    v=np.median(a,axis=axis,keepdims=True)
    return 1.4826*np.median(abs(a-v),axis=axis)


def clean(t,image,components=12):
    finite=np.isfinite(image)
    keep=(np.mean(finite,axis=(1,2))>.90)
    if sum(keep)<80:raise ValueError('too few valid frames, inspect physical detector coverage')
    t=t[keep]
    image=image[keep]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        ref=np.nan_to_num(np.nanmedian(image,axis=0))
    size=len(t)
    good=finite[keep]
    # Robust estimates for scattered light and smooth spatial gradients.
    y,x=np.indices(image.shape[1:])
    B=np.stack([np.ones_like(x),x,y,x**2,x*y,y**2],axis=-1).reshape(-1,6).astype(float)
    target=np.where(good,image-ref,0.).reshape(size,-1)
    mod=np.zeros((size,36))
    grid=np.minimum(5,6*y//image.shape[1])*6+np.minimum(5,6*x//image.shape[2])
    bc=np.zeros((36,6))
    for j in range(36):
        hit=grid.ravel()==j
        bc[j]=np.mean(B[hit],axis=0)
        mod[:,j]=np.median(target[:,hit],axis=1)
    target-=(mod@np.linalg.pinv(bc).T)@B.T
    scatter=mad(target,1)
    use=(scatter>0)&(scatter<np.median(scatter)*2.4)
    target=target[use]
    good=good[use].reshape(use.sum(),-1)
    t=t[use]
    # Estimate common temporal modes from bright pixels. A moving point
    # source occupies each pixel briefly. Clip outliers in the training step.
    target-=np.median(target,axis=0)
    scale=np.maximum(.1,mad(target,0))
    ids=np.flatnonzero((ref.ravel()>np.percentile(ref,65))&(np.mean(good,axis=0)>.98))
    train=np.clip(target[:,ids]/scale[ids],-4.,4.).astype('f8')
    k=len(t)
    vals,v=eigh(train@train.T,subset_by_index=(k-components,k-1))
    design=np.column_stack([np.ones(k),v])
    pinv=np.linalg.pinv(design)
    for _ in range(2):
        s=np.maximum(.12,mad(target,0))
        target-=design@(pinv@np.clip(target,-5*s,5*s))
    target-=np.median(target,axis=0)
    s=mad(target,0)
    valid=(np.mean(good,axis=0)>.98)&(s>.03)&(s<np.median(s)*6)
    sigma=np.maximum(.65*np.median(s),s)
    bad=(~good)|(abs(target)>6*sigma)
    wt=valid[None,:]/sigma[None,:]**2*(~bad)
    wt*=np.clip((np.median(scatter)/scatter[use])**2,.2,2.)[:,None]
    shape=(k,*ref.shape)
    print('clean',len(t),'of',size,'pixels',sum(valid),'of',len(s),'pixel noise',np.percentile(s,[10,50,90]).round(3),flush=True)
    return t,target.reshape(shape),wt.reshape(shape),ref


def smooth(a,wt,sigma=.76):
    # Gaussian matched filter. The sum of squared profile weights
    # uses a kernel narrower by sqrt(2). Calibrate on displaced paths.
    h=gaussian_filter(a*wt,(0,sigma,sigma),mode='constant')
    v=gaussian_filter(wt,(0,sigma/np.sqrt(2),sigma/np.sqrt(2)),mode='constant')/(4*np.pi*sigma**2)
    return h,v


def bins(t,h,v,interval=.28):
    j=np.floor((t-t[0])/interval)
    keys,first,count=np.unique(j,return_index=True,return_counts=True)
    return (np.add.reduceat(t,first)/count,np.add.reduceat(h,first,axis=0),np.add.reduceat(v,first,axis=0),count)


def product(name,force=False):
    path=base/(name.replace(' ','')+'-clean.npz')
    if force or not path.exists():
        t,f,w,sha=source(name)
        t,a,wt,ref=clean(t,f)
        h,v=smooth(a,wt)
        b,p,q,n=bins(t,h,v)
        np.savez_compressed(path,t=b,h=p,v=q,count=n,ref=ref,header=w.to_header().tostring(),sha=sha)
    with np.load(path) as d:
        return d['t'],d['h'],d['v'],d['count'],WCS(fits.Header.fromstring(d['header'].item())),d['sha'].item()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=list(cases))
    product(p.parse_args().name,True)
