"""Independent Gaussian centroids and local sky subtraction in unWISE pixels."""
from heat_stamps import read_stamp
from heat_data import *
from scipy.optimize import least_squares

FWHM={1:6.1,2:6.4,3:6.5,4:12.0}


def fit(data,r,band,scale=1.):
    image,w,center,_=data
    yy,xx=np.indices(image.shape)
    x0,y0=center
    rad=np.hypot(xx-x0,yy-y0)
    ok=np.isfinite(image)
    sky=image[ok&(rad>8)&(rad<22)]
    sigma=1.4826*np.median(abs(sky-np.median(sky)))
    mask=ok&(rad<= (6.5 if band==4 else 5.))
    x=xx[mask]-x0
    y=yy[mask]-y0
    z=(image[mask]-np.median(sky))/sigma
    width=scale*FWHM[band]/2.35482/2.75
    def model(p):
        return p[0]*np.exp(-((x-p[1])**2+(y-p[2])**2)/(2*width**2))+p[3]-z
    def solve(xi,yi):
        return least_squares(model,[max(1.,z.max()),xi,yi,0.],
                     bounds=([0,-3.6,-3.6,-np.inf],[np.inf,3.6,3.6,np.inf]),max_nfev=200)
    candidates=[solve(0.,0.)]
    peak=np.argmax(z-.25*(x**2+y**2))
    if np.hypot(x[peak],y[peak])>1.2 and band>=3:
        candidates.append(solve(*np.clip([x[peak],y[peak]],-3.,3.)))
    best=min(candidates,key=lambda s:s.cost)
    amp,dx,dy,_=best.x
    ra,dec=w.pixel_to_world_values(x0+dx,y0+dy)
    east=(ra-r.xra)*3600*np.cos(np.deg2rad(r.xdec))
    north=(dec-r.xdec)*3600
    return float(east),float(north),amp


def measure(r,images,scale):
    data={}
    for band in range(1,5):
        x,y,peak=fit(images[band],r,band,scale)
        data.update({f'east{band}':x,f'north{band}':y,f'peak{band}':peak})
    for band in range(2,5):
        x=data[f'east{band}']-data['east1']
        y=data[f'north{band}']-data['north1']
        data[f'sep{band}']=np.hypot(x,y)
    data['anchor']=np.hypot(data['east1'],data['north1'])
    return data


def positions(pending=False):
    a=pd.read_csv(OUT/'experiments.csv',dtype={'GaiaEDR3':str})
    rows=[]
    for r in a.itertuples():
        if pending and not (DIR/'stamps'/f'{r.xrow}.tar.gz').exists():continue
        images=read_stamp(r)
        d=measure(r,images,1.)
        for scale,tag in [(.85,'narrow'),(1.15,'wide')]:
            test=measure(r,images,scale)
            for k in [3,4]:d[f'{tag}{k}']=test[f'sep{k}']
        rows.append(dict(xrow=r.xrow,**d))
    q=a.merge(pd.DataFrame(rows),on='xrow')
    q.to_csv(OUT/'positions.csv',index=False)
    print(q[q.matched_to<0][['xrow','score','anchor','sep2','sep3','sep4','peak3','peak4']].round(2).to_string(index=False))
    print(q[q.matched_to>=0][['anchor','sep2','sep3','sep4','peak3','peak4']].describe().round(3))
    return q


if __name__=='__main__':positions()
