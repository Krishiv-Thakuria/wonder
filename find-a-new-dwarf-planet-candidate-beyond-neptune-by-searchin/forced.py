"""Measure at precomputed positions, including images with no catalog peaks."""
import warnings
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates, spline_filter, gaussian_filter
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from pixels import mad,poly,unproject,project,catalog,calibrate,sources,gaia_xy
from gaia import fetch_gaia
from sky import DATA,norm,AS,basis,vec,tdb,observer,unit,lonlat,C
from cfht import fetch
from control import reference

center23=(247.03182,-12.82078)
def image23(r):
    exp=int(r.id[:-1])
    p=fetch(exp,(r.pred_ra,r.pred_dec),.037)
    d=catalog(exp,'ccd17',center23)
    with fits.open(p) as hd:
        return Frame(hd['ccd17'],d,np.load(DATA/f'{exp}_ccd17.npy'),center23,[r.pred_ra,r.pred_dec])

def sample_psf(im,d,n=11):
    """Align and median stack unsaturated point sources."""
    good=d[(d.gaia>0)&(d.sn>25)&(d.peak<24000)&(d.x>n+3)&(d.y>n+3)&(d.x<im.shape[1]-n-3)&(d.y<im.shape[0]-n-3)]
    s=np.median(good.s)
    good=good[abs(good.s-s)<.23]
    if len(good)<8: raise ValueError('too few stars for PSF')
    y,x=np.mgrid[-n:n+1,-n:n+1]
    psfs=[]
    for r in good.itertuples():
        x0,y0=int(r.x),int(r.y)
        cut=im[y0-n-3:y0+n+4,x0-n-3:x0+n+4].astype(float)
        if not np.isfinite(cut).all():continue
        st=map_coordinates(cut,[y+n+3+r.y-y0,x+n+3+r.x-x0])
        st-=np.median(st[x*x+y*y>n*n*.8])
        psfs.append(st/r.peak)
    psf=np.median(psfs,axis=0)
    psf[x*x+y*y>n*n]=0
    return psf/psf.sum(),len(psfs)

class Frame:
    def __init__(self,h,d,fit,origin,pred):
        self.d=d
        self.origin=origin
        self.fit=fit
        self.pred=pred
        self.im=h.data.astype(float)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            self.w=WCS(h.header,naxis=2)
        self.x,self.y=self.pix(np.array([[0.,0.]]))[0]
        self.J=(self.pix(np.eye(2)*.1)-[self.x,self.y])/.1
        self.psf,self.nstar=sample_psf(self.im,d)
        self.pspline=spline_filter(np.pad(self.psf,5))
        self.n=self.pspline.shape[0]//2
        u,v=np.rint([self.x,self.y]).astype(int)
        if min(u,v,self.im.shape[1]-u,self.im.shape[0]-v)<25: raise ValueError('edge')
        self.sky=mad(self.im[v-35:v+36,u-35:u+36])
        self.err=np.hypot(self.sky,0.)
        self.stamp=self.cut(u,v)
        self.uv=np.mgrid[-10:11,-10:11][::-1].reshape(2,-1).T+[u-self.x,v-self.y]
        X=np.column_stack([np.ones(len(self.uv)),self.uv])
        self.basis=np.linalg.qr(X)[0]

    def pix(self,offsets):
        rd=unproject(offsets,self.pred)
        a=project(rd,self.origin)
        xy=a
        for _ in range(4): xy=a-poly(xy)@self.fit
        return self.w.all_world2pix(unproject(xy,self.origin),0,quiet=True)
    def cut(self,u,v):
        return self.im[v-10:v+11,u-10:u+11].ravel()
    def raw(self,delta):
        q=self.uv-delta@self.J
        return map_coordinates(self.pspline,(q[:,::-1]+self.n).T,prefilter=False)
    def filter(self,x):
        return x-self.basis@(self.basis.T@x)
    def measure(self,delta):
        k=self.filter(self.raw(delta))
        flux=k@self.stamp/(k@k)
        err=self.sky/np.sqrt(k@k)
        return flux,err,flux/err
    def residual(self,delta):
        a=self.measure(delta)[0]
        return self.filter(self.stamp-max(0.,a)*self.raw(delta))/self.err
    def null(self,offsets):
        pos=np.rint(self.pix(offsets)).astype(int)
        k=self.filter(self.raw(np.zeros(2)))
        vals=[]
        for x,y in pos:
            st=self.cut(x,y)
            if st.shape!=k.shape or not np.isfinite(st).all(): vals.append(np.nan)
            else: vals.append(k@st/(norm(k)*self.sky))
        return np.array(vals)

def combine(frames):
    def res(d):
        return np.concatenate([f.residual(d) for f in frames])
    sol=least_squares(res,[0.,0.],bounds=(-1.2,1.2))
    cov=np.linalg.inv(sol.jac.T@sol.jac)
    return sol.x,cov

def check_reference(name,rd):
    data=fits.getdata(reference(name,*rd))
    for a,b in zip(data,'griz'):
        sm=gaussian_filter(a,1.8)
        sigma=mad(sm)
        if sigma>0:
            print('DR10',name,b,'smoothed centre / robust noise',round(float((sm[120,120]-np.median(sm))/sigma),2))

def test23():
    d=pd.read_csv(DATA/'T14.csv')
    f=d[d.id.isin(['2880160p','2880169p','2880173p'])]
    fr=[image23(r) for r in f.itertuples()]
    sn=[]
    for r,x in zip(f.itertuples(),fr):
        flux,err,s=x.measure(np.zeros(2))
        print(r.id,'pixel',round(x.x,2),round(x.y,2),'PSF stars',x.nstar,'pre-fit flux,err,S/N',np.round([flux,err,s],3))
        sn.append(s)
    print('combined fixed-position S/N',sum(sn)/np.sqrt(len(fr)))
    delta,cov=combine(fr)
    print('common offset',delta,'random sigma',np.sqrt(np.diag(cov)))
    for x in fr:
        print('offset fit flux,err,S/N',np.round(x.measure(delta),3))
    xy=np.mgrid[-16:17,-16:17].reshape(2,-1).T*3
    xy=xy[norm(xy)>4]
    ns=np.stack([x.null(xy) for x in fr]).sum(axis=0)/np.sqrt(len(fr))
    print('control positions, robust sigma, at least as high',np.isfinite(ns).sum(),mad(ns),np.sum(ns>=sum(sn)/np.sqrt(len(fr))))
    # Concurrent control positions within the same reference footprint.
    with fits.open(reference('cfht23',*center23)) as hd:
        x,y=WCS(hd[0].header,naxis=2).all_world2pix(unproject(xy,center23),0).T
        ix=np.where((x>6)&(y>6)&(x<233)&(y<233))[0]
        q=[]
        for a in hd[0].data[:3]:
            sm=gaussian_filter(a,1.8)
            q.append((sm[np.rint(y[ix]).astype(int),np.rint(x[ix]).astype(int)]-np.median(sm))/mad(sm))
        valid=ix[np.max(q,axis=0)<3]
        print('matched blank controls, at least as high',len(valid),np.sum(ns[valid]>=sum(sn)/np.sqrt(len(fr))))
    check_reference('cfht23',center23)
    check_reference('cfht16',(243.239157,-8.43211))
    mid=f.iloc[1]
    pos=unproject(delta[None],(mid.pred_ra,mid.pred_dec))[0]
    print('combined position at',mid.mjd,pos)
    np.savez(DATA/'cfht23.npz',pos=pos,t=mid.mjd,cov=cov,delta=delta,sn=sn)

if __name__=='__main__':test23()
