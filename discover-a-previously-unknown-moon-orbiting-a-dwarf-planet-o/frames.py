from fetch import rows,cache
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
def read(r):
    key=r['obs_id']
    h=(cache/(key+'.hdr')).read_bytes()
    c={h[i:i+8].decode().strip():h[i+10:i+30].decode().strip() for i in range(0,len(h),80)}
    w=int(c['NAXIS1'])
    img=np.fromfile(cache/(key+'.bin'),dtype='>f4').reshape(-1,w).astype(float)
    img[~np.isfinite(img)]=0
    cd=np.array([[float(c[f'CD{i}_{j}']) for j in (1,2)] for i in (1,2)])*3600
    ctr=np.array([float(c[f'CRPIX{i}'])-1 for i in (1,2)])
    ctr[1]-=max(0,int(ctr[1])-110)
    delta=np.array([float(c[f'{a}_TARG'])-float(c[f'CRVAL{i}']) for a,i in [('RA',1),('DEC',2)]])*3600
    delta[0]*=np.cos(np.deg2rad(float(c['DEC_TARG'])))
    expect=ctr+np.linalg.solve(cd,delta)
    return img,cd,expect,c
def fit(img,x,y):
    x,y=int(round(x)),int(round(y))
    stamp=img[y-4:y+5,x-4:x+5]
    yy,xx=np.mgrid[-4:5,-4:5]
    def err(p):
        a,b,u,v,s=p
        return ((b+a*(1+((xx-u)**2+(yy-v)**2)/s**2)**(-2.2)-stamp)/np.sqrt(25+np.maximum(stamp,0))).ravel()
    p=least_squares(err,[stamp.max(),np.median(stamp),0,0,1.5],bounds=([0,-np.inf,-2,-2,.3],[np.inf,np.inf,2,2,4]),loss='soft_l1',f_scale=4).x
    return np.array([x+p[2],y+p[3]]),p[0],p[4],np.median(abs(err(p)))
def locate(r):
    img,cd,expect,c=read(r)
    x,y=np.round(expect).astype(int)
    if not (10<x<img.shape[1]-10 and 10<y<img.shape[0]-10):x,y=np.array(img.shape[::-1])//2
    d=12 if r["target_name"] in ("2015RR245","QUAOAR") and r["instrument_name"]=="WFC3/UVIS" else 55
    x0,y0=max(5,x-d),max(5,y-d)
    a=img[y0:min(y+d+1,len(img)-5),x0:min(x+d+1,img.shape[1]-5)]
    b=ndi.gaussian_filter(ndi.median_filter(a,3),.8)
    j,i=np.unravel_index(b.argmax(),b.shape)
    pos,amp,width,resid=fit(img,x0+i,y0+j)
    return img,cd,pos,amp,width,resid,expect
if __name__=='__main__':
    import sys
    for r in sorted(rows(),key=lambda r:r['t_min']):
        if not (cache/(r['obs_id']+'.bin')).exists() or (sys.argv[1:] and r['target_name'] not in sys.argv[1:]):continue
        img,cd,pos,amp,width,resid,expect=locate(r)
        print(r['target_name'],r['obs_id'],r['filters'],round(r['t_min'],3),np.round(pos,2),np.round(pos-expect,1),round(amp,1),round(width,2),round(resid,2))
