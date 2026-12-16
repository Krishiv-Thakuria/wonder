"""A two-epoch difference image test along the admissible May 2015 orbits."""
from decam_fp35image import fetch,work,ROOT
from canfind_profile import profile,statecols,predict,observer
from sky import AS,tdb,lonlat,elements,norm,vec,basis
from scipy.ndimage import gaussian_filter,map_coordinates,maximum_filter,minimum_filter
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.wcs import WCS
from pathlib import Path
import numpy as np,pandas as pd,sys

folder=work/'1557'/'full-arc'/'chips'

def load(p,n):
    with fits.open(p/f'full-{n}.fits',memmap=False) as h:
        hd=h[0].header
        assert hd['MD5OK'] and hd['EXPNUM']==n and h[0].verify_checksum()==1
        a=h[0].data.astype(float)
        v=np.isfinite(a)&(a!=0.)
        a=np.where(v,a-np.median(a[v]),0.)
        return a,WCS(hd),hd,v

def at(a,x,y,k=1):
    return map_coordinates(a,[y,x],order=k,mode='constant',cval=0.)

def robust(y):
    m=np.median(y)
    return m,np.median(abs(y-m))*1.4826

def standard(a,valid):
    m,s=robust(a[valid])
    return (a-m)/s

def warp(a,origin,w):
    y,x=np.indices(origin.shape)
    v=w[0].all_pix2world(np.c_[x.ravel(),y.ravel()],0)
    u=w[1].all_world2pix(v,0,quiet=True)
    x1,y1=u.T.reshape(2,*x.shape)
    ok=(x1>5)&(y1>5)&(x1<a.shape[1]-6)&(y1<a.shape[0]-6)
    return at(a,x1,y1,3),ok,x1,y1

def subtract(a,b,valid,s1,s2):
    # Cross-smooth then fit relative flux, shift, curvature and a background plane.
    f=gaussian_filter(a,s2)
    g=gaussian_filter(b,s1)
    y,x=np.indices(a.shape)
    gy,gx=np.gradient(g)
    gxy,gxx=np.gradient(gx)
    gyy=np.gradient(gy,axis=0)
    dm=np.stack([g,gx,gy,gxx,gyy,gxy,x/x.max(),y/y.max(),np.ones_like(g)],axis=-1)
    z=valid.copy()
    for j in range(4):
        coef=np.linalg.lstsq(dm[z],f[z],rcond=None)[0]
        diff=f-dm@coef
        m,d=robust(diff[valid])
        z=valid&(abs(diff-m)<5.*d)
    print('subtraction coefficients',coef.round(4),'scatter',round(d,4),'used',z.sum())
    assert .10<coef[0]<8.
    # Use the same high pass and sign convention in the training and control apertures.
    def filt(u,sig):
        return standard(gaussian_filter(u,sig)-gaussian_filter(u,7.2),valid)
    return filt(diff,1.10),filt(a,s1),filt(b,s2),coef

def family(p,t,w):
    if (p/'may.csv').exists():
        a=profile(pd.read_csv(p/'may.csv'),nr=1526,nv=41)
        s=a.iloc[np.linspace(0,len(a)-1,min(len(a),1500),dtype=int)]
        s=s.reset_index(drop=True)
    else:s=pd.read_csv(p.parent/'add'/'family.csv')
    sky=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
    a,d=lonlat(sky)
    allxy=w.all_world2pix(np.c_[a.ravel(),d.ravel()],0,quiet=True).reshape(len(s),len(t),2)
    return s,allxy

def score(data,loc):
    d,m,n=data
    x,y=np.moveaxis(loc,-1,0)
    p=at(d,x[...,0],y[...,0])
    q=-at(d,x[...,1],y[...,1])
    u=at(m,x[...,0],y[...,0])
    v=at(n,x[...,1],y[...,1])
    return np.minimum(np.minimum(p,q),np.minimum(u,v)),p,q,u,v

def check(n1=452575,n2=452593,p=folder,inject=None):
    a,wa,h,v1=load(p,n1)
    b,wb,k,v2=load(p,n2)
    t=np.array([h['MJD'],k['MJD']])
    s,loc=family(p,t,wa)
    b,valid,xx,yy=warp(b,a,[wa,wb])
    valid&=v1&(at(v2.astype(float),xx,yy)>.99)
    valid=minimum_filter(valid.astype(int),size=33,mode='constant')>0
    s1,s2=h['FWHM']/.263/2.355,k['FWHM']/.263/2.355
    if inject is not None:
        j,snr=inject
        y,x=np.indices(a.shape)
        for im,sig,(u,v) in zip([a,b],[s1,s2],loc[j]):
            sky=robust(im[valid])[1]
            im+=snr*sky/(sig*np.sqrt(np.pi))*np.exp(-.5*((x-u)**2+(y-v)**2)/sig**2)
    d,m,n,coef=subtract(a,b,valid,s1,s2)
    data=d,m,n
    out=p/f'pair-{n1}-{n2}'
    if inject is None:out.mkdir(exist_ok=True)
    def good(l):
        x,y=np.moveaxis(l,-1,0)
        return (at(valid.astype(float),x,y,0)>.5).all(axis=-1)
    ok=good(loc)
    print('valid',sum(ok),'of',len(s),'range',loc[:,0,:].min(axis=0).round(2),loc[:,0,:].max(axis=0).round(2),
          'motion',np.percentile(norm(loc[:,0]-loc[:,1]),[0,50,100]).round(1))
    cols=['score','early','late','direct1','direct2']
    z=pd.DataFrame(dict(zip(cols,score(data,loc))))
    z['idx']=np.arange(len(s))
    z['x'],z['y']=loc[:,0,:].T
    z[['H','r','delta']]=s[['H','r','delta']]
    z=z[ok].sort_values('score',ascending=False)
    if not len(z):return
    # A null corridor translates BOTH positive and negative templates by the same amount.
    # Use only translations with comparable geometric coverage. They overlap.
    grid=np.arange(-144,145,6)
    shifts=np.stack(np.meshgrid(grid,grid),axis=-1).reshape(-1,2)
    shifts=shifts[norm(shifts)>12]
    tests=[]
    for j in range(0,len(shifts),24):
        r=loc[None]+shifts[j:j+24,None,None,:]
        valid_r=good(r)
        ids=np.flatnonzero(valid_r.sum(axis=1)>=.90*sum(ok))
        if not len(ids):continue
        peak=score(data,r[ids])[0]
        tests.extend(np.where(valid_r[ids],peak,-np.inf).max(axis=1))
    v=z.iloc[0]
    print('strongest',v.round(3).to_dict())
    print('translated corridors',len(tests),'at least as strong',sum(np.array(tests)>=v.score))
    # Separate modes in position for review.
    selected=[]
    for i in z.index:
        if not selected or min(norm(loc[i,0]-loc[selected,0]))>3.5:
            selected.append(i)
            if len(selected)==6:break
    print(z.loc[selected].round(3).to_string(index=False))
    if inject is None:
        z.to_csv(out/'score.csv.gz',index=False)
        pd.DataFrame(dict(maximum=tests)).to_csv(out/'translated.csv',index=False)
        np.savez_compressed(out/'maps.npz',diff=d,early=m,late=n,path=loc,valid=valid)
    return z,data,loc

if __name__=='__main__':
    nums=[int(i) for i in sys.argv[1:]]
    check(*nums)
