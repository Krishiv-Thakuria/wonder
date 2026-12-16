"""Measure a held-out June image using subtraction against both flanking observations."""
from decam_juneforecast import *
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares

def subtract_pair(primary,reference):
    a,w,h,v1=primary
    b,w2,k,v2=reference
    b,valid,x,y=warp(b,a,[w,w2])
    valid&=v1&(at(v2.astype(float),x,y)>.99)
    valid=minimum_filter(valid.astype(int),size=37,mode='constant')>0
    d,_,_,param=subtract(a,b,valid,h['FWHM']/.263/2.355,k['FWHM']/.263/2.355)
    return d,valid,param

def estimate(d,center,offset):
    i,j=np.round(center).astype(int)
    yy,xx=np.indices((21,21))-10
    x=xx+i-center[0]
    y=yy+j-center[1]
    z=d[j-10:j+11,i-10:i+11]
    def residual(b):
        dx,dy,tx,ty,amp,ref,width,sky,gx,gy=b
        main=np.exp(-.5*((x-dx)**2+(y-dy)**2)/width**2)
        side=np.exp(-.5*((x-offset[0]-tx)**2+(y-offset[1]-ty)**2)/width**2)
        return (sky+gx*x+gy*y+amp*main-ref*side-z).ravel()
    b=least_squares(residual,[0.,0.,0.,0.,12.,12.,3.,0.,0.,0.],loss='soft_l1',x_scale='jac',
        bounds=([-4.,-4.,-3.,-3.,0.,0.,1.45,-np.inf,-np.inf,-np.inf],
                [4.,4.,3.,3.,np.inf,np.inf,5.,np.inf,np.inf,np.inf]))
    assert b.success
    return dict(x=center[0]+b.x[0],y=center[1]+b.x[1],signal=b.x[4],loss=b.x[5],
                width=b.x[6],err=robust(residual(b.x))[1])

def test(p=folder,freeze=False):
    path=packet/'test.csv'
    r=pd.read_csv(path).set_index('expnum').loc[452584]
    first=pd.read_csv(packet/'centroids.csv').set_index('expnum')
    obj=load(p,452584)
    _,w,h,valid=obj
    valid=valid.copy()
    assert abs(r.mid-h['MJD'])<.000001
    center=w.all_world2pix([[r.ra,r.dec]],0,quiet=True)[0]
    print('prediction',center,h['MJD'],h['MD5OK'],h['RAWCHECK'],h['EXTCHECK'])
    rows=[];maps=[]
    for n in [452575,452593]:
        ref=load(packet,n)
        v=first.loc[n]
        target=w.all_world2pix([[v.ra,v.dec]],0,quiet=True)[0]
        d,ok,c=subtract_pair(obj,ref)
        valid&=ok
        maps.append(d)
        a=estimate(d,center,target-center)
        uv=w.all_pix2world([[a['x'],a['y']]],0)[0]
        rows.append(dict(ref=n,**a,ra=uv[0],dec=uv[1],offset=AS*norm(vec(*uv)-vec(r.ra,r.dec)),
            value=at(d,center[:1],center[1:])[0]))
    t=pd.DataFrame(rows)
    print(t.round(7).to_string(index=False))
    avg=t[['ra','dec']].mean().to_numpy()
    print('joint miss arcsec',AS*norm(vec(*avg)-vec(r.ra,r.dec)))
    yy,xx=np.where(valid)
    ii=np.flatnonzero(((xx-center[0])**2+(yy-center[1])**2>16.**2)&(xx%8==0)&(yy%8==0))
    controls=np.minimum(maps[0][yy[ii],xx[ii]],maps[1][yy[ii],xx[ii]])
    print('at least as strong',sum(controls>=t.value.min()),'of',len(controls),'fixed grid')
    if freeze:
        t.to_csv(p/'middle.csv',index=False)
        np.savez_compressed(p/'middle-check.npz',early=maps[0],late=maps[1],valid=valid)
    return t
if __name__=='__main__':
    t=test(packet)
    assert t.offset.max()<.10 and t.value.min()>12
