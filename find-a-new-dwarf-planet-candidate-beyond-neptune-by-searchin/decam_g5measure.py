"""Forced measurements at published sky positions with local Gaia and PS1 controls."""
from decam_g5july import *
from pixels import gaia_xy,extract,mad,project,unproject
from decam_june1557 import at,robust,gaussian_filter,minimum_filter
from scipy.spatial import cKDTree
from scipy.optimize import least_squares

def offsets():
    v=np.mgrid[-14:15,-14:15].reshape(2,-1).T*2.55
    return np.vstack([[0.,0.],v[norm(v)>4.5]])

def align(g,r,im,valid,w,sigma,noise):
    # Fit only a translation to the calibrated WCS using propagated Gaia DR3 stars.
    origin=np.array([r.pra,r.pdec])
    q=g[(g.ruwe<1.5)&g.phot_g_mean_mag.between(14.5,20.7)&g.pmra.notna()].copy()
    xy=gaia_xy(q,r.mid,origin)
    coords=unproject(xy,origin)
    x,y=w.all_world2pix(coords,0,quiet=True).T
    ok=at(valid.astype(float),x,y)>.99
    x1,y1=np.round([x[ok],y[ok]]).astype(int)
    z=extract(im,x1,y1,noise,sigma)
    meas=project(w.all_pix2world(z[['x','y']].to_numpy(),0),origin)
    err=meas-xy[ok]
    z['east'],z['north']=err.T
    z['id']=q.source_id.to_numpy()[ok]
    use=(z.sn>9)&z.s.between(.65*sigma,1.48*sigma)&(norm(err)<.46)
    z=z[use].copy()
    if len(z)<4:raise ValueError('few reference stars')
    delta=z[['east','north']].median().to_numpy()
    sigma=z.s.median()
    return origin,z,delta,sigma

def field(im,sigma,valid):
    kernel=gaussian_filter(im,sigma)-gaussian_filter(im,sigma*3.3)
    mu,bg=robust(kernel[valid])
    return kernel-mu,bg

def calibrate(ps,w,delta,origin,r,valid,img,noise):
    b=r.band+'MeanPSFMag'
    d=ps[(ps.nDetections>=8)&ps[b].between(16.7,20.9)&ps[b+'Err'].between(.0001,.09)].copy()
    xy=project(d[['raMean','decMean']].to_numpy(),origin)
    x,y=w.all_world2pix(unproject(xy+delta,origin),0,quiet=True).T
    v=at(valid.astype(float),x,y)>.99
    response=at(img,x,y)
    v&=response>7.*noise
    z=d[v].copy()
    z['response']=response[v]
    z['zp']=z[b]+2.5*np.log10(z.response)
    if len(z)<3:return np.nan,np.nan,z
    keep=abs(z.zp-z.zp.median())<max(.10,3.*mad(z.zp.to_numpy()))
    z=z[keep].copy()
    return z.zp.median(),mad(z.zp.to_numpy()),z

def centroid(im,x0,y0,sigma,noise):
    i,j=np.round([x0,y0]).astype(int)
    yy,xx=np.mgrid[-9:10,-9:10]
    x,y=xx+i-x0,yy+j-y0
    z=im[yy+j,xx+i]
    def resid(b):
        u,v,a,c,m,n=b
        return ((a*np.exp(-.5*((x-u)**2+(y-v)**2)/sigma**2)+c+m*x+n*y-z)/noise).ravel()
    sol=least_squares(resid,[0.,0.,noise*1.6,np.median(z),0.,0.],loss='soft_l1',x_scale='jac',
            bounds=([-4.,-4.,0.,-np.inf,-np.inf,-np.inf],[4.,4.,np.inf,np.inf,np.inf,np.inf]))
    cov=np.linalg.pinv(sol.jac.T@sol.jac)
    return x0+sol.x[0],y0+sol.x[1],sol.x[2]/noise,np.sqrt((cov[0,0]+cov[1,1])*.5)

def one(path,r,g,ps):
    with fits.open(path,memmap=False) as hd:
        assert hd[0].verify_checksum()==1 and hd[0].verify_datasum()==1
        h=hd[0].header
        assert h['EXPNUM']==r.expnum and h['RAWCHECK']=='0xffffffff'
        assert h['ARCHIVE']==r.md5sum and abs(h['MJD']-r.mid)<.0001 and h['BAND']==r.band
        a=hd[0].data.astype(float)
        w=wcs(h)
    v=np.isfinite(a)&(a!=0.)
    valid=minimum_filter(v.astype(int),size=33,mode='constant')>0
    bg,noise=robust(a[v])
    im=np.where(v,a-bg,0.)
    sigma=h.get('FWHM',5.)/2.355
    if not 1.<sigma<4.7:sigma=2.
    origin,gaia,delta,sigma=align(g,r,im,valid,w,sigma,noise)
    img,s=field(im,sigma,valid)
    zp,scatter,stars=calibrate(ps,w,delta,origin,r,valid,img,s)
    off=offsets()
    sky=unproject(off+delta,origin)
    x,y=w.all_world2pix(sky,0,quiet=True).T
    signals=at(img,x,y)/s
    signals[at(valid.astype(float),x,y)<.999]=np.nan
    bv=ps[(ps.nDetections>=5)&ps[r.band+'MeanPSFMag'].between(1.,20.5)]
    nearby=cKDTree(project(bv[['raMean','decMean']].to_numpy(),origin)).query(off)[0]
    U=signals[0]
    controls=signals[(nearby>2.5)&(norm(off)>0.)&np.isfinite(signals)]
    flux=U*s
    mag=zp-2.5*np.log10(flux) if flux>0. else np.nan
    if not np.isfinite(U):raise ValueError('predicted location is masked')
    cx,cy,amp,err=centroid(im,x[0],y[0],sigma,noise)
    actual=project(w.all_pix2world([[cx,cy]],0),origin)[0]-delta
    ra,dec=unproject(actual[None],origin)[0]
    z=dict(expnum=r.expnum,mid=r.mid,band=r.band,valid=bool(np.isfinite(U)),value=U,noise=s,psfsig=sigma,
        nearby=nearby[0],nref=len(gaia),east=delta[0],north=delta[1],errframe=mad(gaia[['east','north']].to_numpy(),axis=0).max(),
        ncal=len(stars),zp=zp,zpdisp=scatter,mag=mag,above=sum(controls>=U),n=len(controls),ra=ra,dec=dec,
        dx=actual[0],dy=actual[1],miss=norm(actual),amplitude=amp,errpix=err)
    return z,signals,nearby,gaia,stars
def july(root=home):
    gaia=pd.read_csv(root/'gaia.csv')
    ps=pd.read_csv(root/'ps1-1019262.csv')
    rows=[];values=[];gaps=[]
    plan=pd.read_csv(dest/'mosaic.csv')
    for r in plan.itertuples():
        path=root/f's30-{r.expnum}.fits'
        if not path.exists():continue
        try:z,v,u,_,_=one(path,r,gaia,ps)
        except ValueError as e:print('unused',r.expnum,e);continue
        rows.append(z)
        values.append(v)
        gaps.append(u)
    if not rows:return
    q=pd.DataFrame(rows)
    print(q.round(5).T.to_string(),flush=True)
    v=np.stack(values);u=np.stack(gaps)
    ok=np.isfinite(v).all(axis=0)&(u.min(axis=0)>2.5)
    joint=np.sum(np.clip(v,-5.,5.),axis=0)/np.sqrt(len(v))
    print('fixed stack',joint[0],'target clear',ok[0],'above',sum(ok[1:]&(joint[1:]>=joint[0])),'of',sum(ok[1:]),flush=True)
    return q,v,u
if __name__=='__main__':july()
