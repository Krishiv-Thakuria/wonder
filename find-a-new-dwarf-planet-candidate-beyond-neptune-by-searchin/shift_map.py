"""Common matched-filter grid for digital tracking. No input ephemerides."""
import time,argparse
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter,map_coordinates,maximum_filter
from scipy.interpolate import RectBivariateSpline
from blind_catalog import wcs,output_dir,input_path,fits,fields
from pixels import project,unproject,poly,mad

# A sample roughly every 1.25 detector pixels. Int16 in hundredths of the
# robust blank-sky scatter. A masked pixel is encoded separately.
STEP=.24
BAD=-32768

def layout(key):
    return int(round(3600*fields[key][2]/STEP))

def path(key,exp):
    return output_dir(key,exp)/'score.npy'

def pixel(w,center,fit,xy):
    actual=xy
    for _ in range(4):actual=xy-poly(actual)@fit
    return w.all_world2pix(unproject(actual,center),0,quiet=True)

def sky(w,center,fit,px):
    xy=project(w.all_pix2world(px,0),center)
    return xy+poly(xy)@fit

def response(im,width):
    # Difference of Gaussians removes constant sky and smooth gradients.
    a=im.astype(np.float32)
    t=a[::6,::6]
    valid=t[np.isfinite(t)&(t>1)]
    bg=np.median(valid)
    sd=mad(valid)
    bad=~np.isfinite(a)|(a<bg-7*sd)|(a>bg+29000)
    a=np.clip(np.nan_to_num(a-bg),-7*sd,500*sd)
    s=gaussian_filter(a,width)-gaussian_filter(a,3.8*width)
    good=~maximum_filter(bad,size=13)
    sample=s[::4,::4][good[::4,::4]]
    med=np.median(sample)
    noise=mad(sample)
    s=(s-med)/noise
    s[~good]=np.nan
    return s,noise

def add(board,h,meta,fit,center):
    w=wcs(h)
    ny,nx=h.shape
    half=board.shape[0]//2
    corners=sky(w,center,fit,np.array([[0.,0],[nx,0],[0,ny],[nx,ny]]))
    lo=np.maximum(0,(corners.min(axis=0)/STEP+half-10).astype(int))
    hi=np.minimum(2*half,(corners.max(axis=0)/STEP+half+11).astype(int))
    if (hi<=lo).any():return 0
    # Distortion maps are smooth. Interpolate the inverse transformation on a
    # sparse mesh. Check withheld midpoints directly against the WCS.
    xs=np.linspace(lo[0],hi[0],max(6,int((hi[0]-lo[0])/90)+2))
    ys=np.linspace(lo[1],hi[1],max(6,int((hi[1]-lo[1])/90)+2))
    def native(x,y):
        xy=np.stack(np.meshgrid(x,y),axis=-1)
        p=pixel(w,center,fit,(xy.reshape(-1,2)-half)*STEP)
        return p.reshape(xy.shape)
    uv=native(xs,ys)
    sx,sy=[RectBivariateSpline(ys,xs,z) for z in uv.transpose(2,0,1)]
    xm,ym=(xs[1:]+xs[:-1])*.5,(ys[1:]+ys[:-1])*.5
    err=float(np.max(abs(np.stack([sx(ym,xm),sy(ym,xm)],axis=-1)-native(xm,ym))))
    if err>.02 or not np.isfinite(err):raise ValueError(f'grid distortion error {err}')
    score,noise=response(h.data,meta.width)
    x=np.arange(lo[0],hi[0])
    for k in range(lo[1],hi[1],256):
        y=np.arange(k,min(k+256,hi[1]))
        u,v=sx(y,x),sy(y,x)
        z=map_coordinates(score,[v,u],order=1,cval=np.nan)
        ok=(u>12)&(u<nx-13)&(v>12)&(v<ny-13)&np.isfinite(z)
        cut=board[k:k+len(y),lo[0]:hi[0]]
        cut[ok]=np.rint(z[ok]*100).clip(-32000,32000).astype(np.int16)
    return err

def run(key,exp):
    dest=path(key,exp)
    if dest.exists():return
    start=time.monotonic()
    meta=pd.read_csv(output_dir(key,exp)/'chips.csv')
    half=layout(key)
    m=np.full((2*half,2*half),BAD,np.int16)
    errs=[]
    with fits.open(input_path(key,exp),memmap=False) as hd:
        for row in meta.itertuples():
            fit=np.load(output_dir(key,exp)/(row.ccd+'.npy'))
            errs.append(add(m,hd[row.ccd],row,fit,fields[key][:2]))
    t=m[::8,::8]
    sm=t[t!=BAD].astype(float)/100
    tmp=dest.with_suffix('.tmp.npy')
    np.save(tmp,m)
    tmp.replace(dest)
    print(time.ctime(),key,exp,'coverage',round(np.mean(m!=BAD),4),'WCS max pix',round(max(errs),6),
          'noise',round(mad(sm),3),'seconds',round(time.monotonic()-start,1),flush=True)

def produce(keys,wait):
    pending=[(k,e) for k in keys for e in fields[k][3]]
    deadline=time.monotonic()+wait
    while pending:
        for key,exp in pending.copy():
            if (output_dir(key,exp)/'peaks.csv').exists():
                try:run(key,exp)
                except Exception as e:print('error',key,exp,repr(e),flush=True)
                pending.remove((key,exp))
        if not pending or time.monotonic()>deadline:break
        time.sleep(15)
    if pending:print('missing catalogs',pending,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',choices=list(fields))
    p.add_argument('--wait',type=float,default=0)
    a=p.parse_args()
    produce(a.fields,a.wait)
