from reference import *
from scipy.ndimage import map_coordinates, gaussian_filter, maximum_filter
from scipy.optimize import least_squares
import warnings
warnings.filterwarnings('ignore',category=Warning,module='astropy')

def mad(arr):
    return 1.4826*np.nanmedian(np.abs(arr-np.nanmedian(arr)))

def difference(h):
    sci,head=fetch(h);ref,rhead=reference(h);w=WCS(head);rw=WCS(rhead)
    x0,y0=w.all_world2pix([[h['ra'],h['dec']]],0)[0]
    y,x=np.indices(sci.shape); sx,sy=rw.all_world2pix(*w.all_pix2world(x,y,0),0)
    # Empirical image-matching kernel and tilted plane, excluding target region
    tmpl=map_coordinates(np.nan_to_num(ref-np.nanmedian(ref)),[sy,sx],order=3)
    valid=(sx>5)&(sy>5)&(sx<ref.shape[1]-6)&(sy<ref.shape[0]-6)&(np.hypot(x-x0,y-y0)>min(35,max(8,h['a3']+4)))&np.isfinite(sci)&(abs(tmpl)<3000)
    A=np.stack([np.roll(tmpl,(j,k),(0,1)) for j in range(-2,3) for k in range(-2,3)]+[np.ones_like(x),x/100,y/100],axis=-1)
    good=valid.copy(); bg=np.nanmedian(sci)
    for _ in range(4):
        a=A[good]; b=sci[good]-bg; sol=np.linalg.solve(a.T@a+np.diag([10000]*25+[0]*3),a.T@b)
        diff=sci-bg-A@sol; noise=mad(diff[good]);good=valid&(np.abs(diff)<4*noise)
    sig=max(.75,float(h['seeing'])/2.355); sm=gaussian_filter(np.nan_to_num(diff),sig)
    sn=sm/mad(sm[good]);sn[:5,:]=sn[-5:,:]=sn[:,:5]=sn[:,-5:]=0
    return sci,tmpl,diff,sn,w,x0,y0,sig,noise

def peaks(h,products):
    sci,tmpl,diff,sn,w,x0,y0,sig,noise=products
    yy,xx=np.where((sn==maximum_filter(sn,4))&(sn>=3))
    order=np.argsort(np.hypot(xx-x0,yy-y0));out=[]
    for j in order:
        x,y=xx[j],yy[j];ra,dec=w.all_pix2world([[x,y]],0)[0]
        out.append(((ra-h['ra'])*3600*np.cos(np.deg2rad(dec)),(dec-h['dec'])*3600,sn[y,x],x,y))
    return np.array(out).reshape(-1,5)

if __name__=='__main__':
    for arg in sys.argv[1:]:
        key,side=arg.split(':')
        for i,h in enumerate(frames(key,side)):
            if not (cache/(h['filefracday']+'.ref.fits')).exists(): continue
            p=difference(h);pts=peaks(h,p);print(key,side,i,h['obsdate'][:16],h['filtercode'],np.round(pts[np.hypot(pts[:,0],pts[:,1])<max(6,h['a3']+1),:3][:8],1).tolist(),flush=True)
