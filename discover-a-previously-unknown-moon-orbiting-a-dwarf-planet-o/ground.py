"""Identify Gemini NIRI tracks against locally aligned star fields."""
from niri import *
from datetime import datetime
from scipy.optimize import least_squares
def motion(rs):
    h=fits.getheader(cache/rs[0]['filename'])
    times=np.array([(datetime.fromisoformat(r['ut_datetime'])-datetime.fromisoformat(rs[0]['ut_datetime'])).total_seconds() for r in rs])
    return times[:,None]*np.array([np.sign(h['CD1_1'])*15*h['RATRACK']*np.cos(np.deg2rad(h['DEC'])),h['DECTRACK']])[None,:]/.1162
def peak(img,x,y,k=7):
    i,j=round(x),round(y)
    yy,xx=np.mgrid[-k:k+1,-k:k+1]
    data=img[j-k:j+k+1,i-k:i+k+1]
    def residual(p):
        u,v,a,s,t,r,b=p
        X,Y=(xx-u)/s,(yy-v)/t
        return (a*(1+X*X+Y*Y-2*r*X*Y)**-2.5+b-data).ravel()
    amp=max(data[k-2:k+3,k-2:k+3].max(),1)
    sig=max(2,np.median(abs(data))*.8)
    p=least_squares(residual,[0,0,amp,4,4,0,0],bounds=([-4,-4,0,1,1,-.7,-np.inf],[4,4,np.inf,12,12,.7,np.inf]),loss='soft_l1',f_scale=sig,max_nfev=80).x
    return np.array([i+p[0],j+p[1],*p[2:]])
anchors={'2009-06-24':(19,59),'2009-08-06':(-61,29),'2011-08-16':(118,48)}
def align(key,rs):
    fn=cache/('field'+key[0]+'.npz')
    if fn.exists() and key[0]!='2011-08-16':
        d=np.load(fn)
        return d['a'],d['p'],d['track']
    a,p=load(rs)
    tr=motion(rs)
    p=np.array([peak(im,*(e+anchors[key[0]]))[:2]-anchors[key[0]] for im,e in zip(a,p)])
    np.savez(fn,a=a,p=p,track=tr)
    return a,p,tr
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]!='J':continue
        a,p,tr=align(key,rs)
        y,x=np.mgrid[-150:151,-150:151]
        print(key,'track',tr[-1])
        for mode in [0,1]:
            z=np.median([ndi.map_coordinates(im,[y+v,x+u],order=1) for im,(u,v) in zip(a,p+mode*tr)],axis=0)
            b=ndi.gaussian_filter(z,1.5)
            j,i=np.where((b==ndi.maximum_filter(b,11))&(b>5))
            print(mode,sorted([(round(float(b[J,I]),1),I.item()-150,J.item()-150) for J,I in zip(j,i) if abs(I-150)<100 and abs(J-150)<75],reverse=True)[:10],flush=True)
