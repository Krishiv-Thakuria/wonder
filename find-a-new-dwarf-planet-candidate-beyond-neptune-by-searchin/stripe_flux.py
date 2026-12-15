"""Measure the flux at a family of physically allowed Sloan sky positions."""
from stripe_frames import *
from scipy.ndimage import gaussian_filter,maximum_filter,map_coordinates
from scipy.signal import fftconvolve
from astropy.time import Time
from sky import lonlat
from pathlib import Path


def mad(a):
    return 1.4826*np.nanmedian(abs(a-np.nanmedian(a)))


def kernel(im):
    noise=mad(im[::4,::4])
    s=gaussian_filter(im,1.4)
    p=(s==maximum_filter(s,size=15))&(s>4*noise)&(s<125*noise)
    y,x=np.nonzero(p)
    ok=(y>14)&(x>14)&(y<im.shape[0]-15)&(x<im.shape[1]-15)
    y,x=y[ok],x[ok]
    k=np.argsort(-s[y,x])[:180]
    y=y[k].astype(float)
    x=x[k].astype(float)
    b,a=np.mgrid[-9:10,-9:10]
    radius=np.hypot(a,b)
    for j in range(4):
        z=map_coordinates(im,[y[:,None,None]+b,x[:,None,None]+a],order=1)
        sky=np.median(z[:,radius>7],axis=1)
        z=z-sky[:,None,None]
        c=z*np.exp(-.5*(radius/2.2)**2)
        wt=c.sum((1,2))
        dx=(c*a).sum((1,2))/wt
        dy=(c*b).sum((1,2))/wt
        use=(wt>10*noise)&(np.hypot(dx,dy)<1.25)
        if use.sum()<5:raise ValueError('too few stars')
        x=x[use]+dx[use]
        y=y[use]+dy[use]
        z=z[use]
    psf=np.median(z/z[:,8:11,8:11].sum((1,2))[:,None,None],axis=0)
    psf=np.maximum(0.,psf)*(radius<7)
    psf/=psf.sum()
    width=2.355*np.sqrt((psf*radius**2).sum()/2)
    h=psf-psf.mean()
    h/=(h*psf).sum()
    return h,psf,len(x),width


def fluxmap(im):
    im=im.astype(np.float32)
    good=np.isfinite(im)
    im[~good]=0
    h,psf,n,width=kernel(im)
    response=fftconvolve(im,h[::-1,::-1].astype('f4'),mode='same')
    response[~good]=np.nan
    return response,psf,n,width


def inject(im,psf,x,y,rng,flux,bias,scale):
    # Draw independent blank positions along shifted predictions. Apply
    # exactly the linear flux estimator used on the original frames to
    # real pixels and to those pixels plus a subpixel artificial source.
    h=psf-psf.mean()
    h/=(h*psf).sum()
    k=rng.integers(0,len(x),size=750)
    phi=rng.uniform(0,2*np.pi,len(k))
    r=rng.uniform(70,295,len(k))
    px=x[k]+r*np.cos(phi)
    py=y[k]+r*np.sin(phi)
    good=(px>15)&(py>15)&(px<im.shape[1]-16)&(py<im.shape[0]-16)
    px=px[:256]
    py=py[:256]
    good=good[:256]
    px=np.where(good,px,50.)
    py=np.where(good,py,50.)
    j,i=np.mgrid[-9:10,-9:10]
    def err(amp):
        f=0
        for dx in (0,1):
            for dy in (0,1):
                ix=np.floor(px).astype(int)+dx
                iy=np.floor(py).astype(int)+dy
                patch=im[iy[:,None,None]+j,ix[:,None,None]+i]
                planted=map_coordinates(psf,[j+9+(iy-py)[:,None,None],i+9+(ix-px)[:,None,None]],order=3)
                wt=(1-abs(px-ix))*(1-abs(py-iy))
                f=f+wt*np.sum((patch+amp*planted)*h,axis=(1,2))
        return np.where(good,(f-bias)/scale,np.nan)
    plain=err(0.)
    added=err(flux)
    return plain,added


def evaluate(r,s,a,band,w,flux):
    im,ast,head,digest=get(w,r,band)
    # Header TAI is the band-specific frame time. Include the delay to
    # the predicted central scan row. Variation over this field is <40s.
    xx,yy=ast.all_world2pix([[r.ra,r.dec]],0)[0]
    time=Time(head['TAI']/86400+yy*3.0471e-7,format='mjd',scale='tai').utc.mjd
    t=np.array([time])
    pts=predict(s,tdb(t)-a.epoch,observer(t,site))[0][:,0]
    ra,dec=lonlat(pts)
    x,y=ast.all_world2pix(ra,dec,0)
    f,psf,n,width=fluxmap(im)
    # Keep only tracks with a clear aperture. Use common shifted
    # trajectories as empirical controls for the full orbit search.
    rng=np.random.default_rng(1902)
    angles=rng.uniform(0,2*np.pi,128)
    radii=rng.uniform(26,130,128)
    shift=np.vstack([[0.,0.],np.c_[radii*np.cos(angles),radii*np.sin(angles)]])
    cd=np.linalg.inv(ast.pixel_scale_matrix)
    dx,dy=(shift@cd.T/3600.).T
    def measure(x,y):
        z=map_coordinates(f,[y,x],order=1,cval=np.nan)
        return np.where((x>12)&(y>12)&(x<f.shape[1]-13)&(y<f.shape[0]-13),z,np.nan)
    near=f[max(15,int(yy)-315):min(f.shape[0]-15,int(yy)+315),
           max(15,int(xx)-315):min(f.shape[1]-15,int(xx)+315)]
    bias=np.nanmedian(near)
    noise=mad(near)
    if not np.isfinite(noise) or noise<=0:raise ValueError('noise estimate')
    # Exposure centers from the catalog are useful independent calibration points.
    center=float(measure(np.array([xx]),np.array([yy]))[0]-bias)
    record=dict(run=int(r.run),band=band,initial=int(r.initial),time=time,sha256=digest,
        field=int(r.field),camcol=int(r.camcol),rerun=int(r.rerun),ra=r.ra,dec=r.dec,
        stars=n,width=width*.396,center=center,noise=noise,signal=center/noise,limit5=22.5-2.5*np.log10(5*noise))
    print('image',r.run,band,'stars',n,'FWHM proxy',round(width*.396,2),'depth',round(record['limit5'],2),
          'at center',round(center,3),round(center/noise,2),flush=True)
    value=np.stack([measure(x+h,y+v)-bias for h,v in zip(dx,dy)])
    if r.initial:return record,value,None
    plain,added=inject(im,psf,x,y,np.random.default_rng(2004),flux,bias,noise)
    record.update(injections=np.isfinite(added).sum(),expected=flux,response=float(np.nanmedian(added-plain)),
                  recovered=int(sum(added>3)),false=int(sum(plain>3)))
    return record,value,(plain,added)


def run(i,case,live,codes=None):
    w=out/f'{i:03d}'
    table=pd.read_csv(w/f'frames-{case}.csv')
    b=pd.read_csv(w/'pairs.csv').iloc[case]
    d=pd.read_csv(w/'sources.csv')
    d=d[d.id.isin([b['first'],b['last']])].sort_values('mjd')
    a,s=grid(d)
    print('state count',len(s),flush=True)
    if not len(s):return
    rows=[]
    injections=[]
    obs=[]
    dates=[]
    for r in table.sort_values('initial',ascending=False).itertuples():
        for band in 'rig':
            if (ROOT/'halt').exists():return
            tag=f'{int(r.run)}{band}'
            if codes and tag not in codes:continue
            path=w/f'frame-{band}-{int(r.run):06d}-{int(r.camcol)}-{int(r.field):04d}.fits.bz2'
            if not path.exists() and not live:continue
            try:rec,y,plant=evaluate(r,s,a,band,w,10**((22.5-d[band].mean())/2.5))
            except (ValueError,requests.RequestException) as exc:
                print('skip',tag,str(exc)[:110],flush=True)
                if getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
                continue
            rows.append(rec)
            if r.initial:continue
            injections.append(plant)
            dates.append(r.run)
            sn=y/rec['noise']
            # Winsorize confusing bright stars. Keep every flux in the
            # unshifted sample for magnitude and consistency checks.
            obs.append(sn.astype(np.float32))
    if not len(obs):return
    tab=pd.DataFrame(rows)
    tab.to_csv(w/'photometry.csv',index=False)
    np.save(w/'injections.npy',np.asarray(injections))
    np.save(w/'flux-zero.npy',np.array([z[0] for z in obs]))
    scores=np.zeros_like(obs[0])
    count=np.zeros_like(scores,dtype=np.int16)
    n=np.zeros_like(scores,dtype=np.int16)
    for run in sorted(set(dates)):
        total=np.zeros_like(scores)
        num=np.zeros_like(count)
        for key,z in zip(dates,obs):
            if key!=run:continue
            total+=np.nan_to_num(z.clip(-5,5))
            num+=np.isfinite(z)
        daily=total/np.sqrt(num.clip(1))
        scores+=daily.clip(-5,5)
        count+=(daily>3)
        n+=(num>0)
    print('days',len(set(dates)),'max active',n[0].max(),flush=True)
    score=np.where(n>=2,scores/np.sqrt(n.clip(1)),-np.inf)
    for text,q in [('score',score),('count',count.astype(float))]:
        best=q.max(axis=1)
        idx=q[0].argmax()
        print(text,'max',best[0],'state',idx,'controls >=',int(sum(best[1:]>=best[0])),'/ 128 median',np.median(best[1:]),flush=True)
    z=pd.DataFrame(dict(index=np.arange(len(s)),r=norm(s[:,:3]),value=score[0],support=count[0],days=n[0]))
    for rec,v in zip(tab[tab.initial==0].itertuples(),obs):
        z[str(rec.run)+rec.band]=v[0]
    z.to_csv(w/'state-flux.csv.gz',index=False)
    print(z.nlargest(3,'value').round(3).to_string(index=False))
    pd.DataFrame(dict(high=score.max(axis=1),support=count.max(axis=1))).to_csv(w/'shift-flux.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('case',nargs='?',type=int,default=0)
    p.add_argument('--live',action='store_true')
    p.add_argument('--codes',nargs='+')
    a=p.parse_args()
    run(a.tile,a.case,a.live,a.codes)
