"""Check the exploratory offset peak using each exposure and its temporal references."""
import numpy as np,pandas as pd
from sky import DATA,AS,vec,basis,norm,tdb,elements
from legacy import frames,score
from pixels import project,unproject,mad
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from astropy.wcs import WCS,FITSFixedWarning
from sweep import setup
from orbit import Fit
import warnings

def centroid(frame,rd):
    r,h,im,psf=frame
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(h,naxis=2)
    x,y=w.all_world2pix([rd],0,quiet=True)[0]
    x0,y0=round(x),round(y)
    if min(x0,y0,im.shape[1]-x0,im.shape[0]-y0)<12:return None
    Y,X=np.mgrid[-9:10,-9:10].reshape(2,-1)
    cut=im[y0+Y,x0+X]
    background=np.nanmedian(im)
    amp=mad(im[np.isfinite(im)])
    if not np.isfinite(cut).all() or amp<=0 or psf is None:return None
    c=(psf.shape[0]-1)/2
    Q=np.linalg.qr(np.stack([np.ones(len(X)),X,Y],1))[0]
    def filt(a):return a-Q@(Q.T@a)
    def profile(delta):
        kernel=map_coordinates(psf,[c+Y+y0-y-delta[1],c+X+x0-x-delta[0]])
        k=filt(kernel)
        flux=k@cut/(k@k)
        return k,flux
    def residual(delta):
        k,flux=profile(delta)
        return (filt(cut)-max(0,flux)*k)/amp
    opt=least_squares(residual,[0.,0.],bounds=(-4.5,4.5))
    k,flux=profile(opt.x)
    pos=w.all_pix2world([[x+opt.x[0],y+opt.x[1]]],0)[0]
    err=np.nan
    if flux>0 and np.linalg.matrix_rank(opt.jac)==2:
        err=np.sqrt(np.linalg.inv(opt.jac.T@opt.jac).trace()/2)*.263
    q=project(pos[None],rd)[0]
    return dict(ra=pos[0],dec=pos[1],de=q[0],dn=q[1],fit_sn=flux*norm(k)/amp,
                err=err,chi=2*opt.cost/(len(X)-6),sky=background,noise=amp,height=(cut.max()-background)/amp,
                floor=(cut.min()-background)/amp,mag=r['ccdzpt']+2.5*np.log10(r['exptime']/flux) if flux>0 else np.nan,
                dra=r['ccdraoff'],ddec=r['ccddecoff'])

def measure():
    f,_=setup('gct')
    d=pd.read_csv(DATA/'hits-gct.csv')
    if set(d.exp)!={510296,511918,511919,634011,635580,803341,803700}:
        raise ValueError('Run targeted.py gct first to replay the frozen search')
    f.state-=2.925*np.load(DATA/'sweep-profile-gct.npz')['axis']
    pred,cov,_=f.predict(d.mjd.values,'W84')
    out=[]
    refs=[]
    for r,p in zip(d.itertuples(),pred):
        for frame in frames(DATA/'legacy'/(r.tag+'.tgz')):
            meta=frame[0]
            if int(meta['expnum'])==r.exp:
                a=centroid(frame,p)
                if a is not None:out.append(dict(exp=r.exp,band=r.band,mjd=r.mjd,**a))
                continue
            if abs(meta['mjd_obs']-r.mjd)<.5:continue
            m=score(frame,p)
            if m:refs.append(dict(target=r.exp,**m))
    o=pd.DataFrame(out).sort_values('mjd')
    o.to_csv(DATA/'refine.csv',index=False)
    print(o.round(4).to_string(index=False))
    ref=pd.DataFrame(refs)
    ref.to_csv(DATA/'refine-control.csv',index=False)
    print(ref.groupby('target').sn.agg(['count','min','median','max']).round(2))

def merged():
    from second import link
    from validate import samples
    f,a=link()
    data=pd.DataFrame(dict(ra=a['ra'],dec=a['dec'],mjd=a['mjd'],sigma=.18))
    other=pd.read_csv(DATA/'refine.csv')
    refs=pd.read_csv(DATA/'refine-control.csv')
    # Exclude strong persistent sources using all unrelated epochs at each location.
    contaminated=refs.groupby('target').sn.median().abs()>3
    good=other[(other.fit_sn>6)&(other.chi<2)&~other.exp.isin(contaminated[contaminated].index)].copy()
    print('accepted',good.exp.values)
    good['sigma']=np.hypot(.10,good.err)
    d=pd.concat([data,good],ignore_index=True)
    def fit(x):
        h=Fit(x.mjd.values,'W84',x.ra.values,x.dec.values,x.sigma.values,epoch=f.epoch,limits=(53000,64000))
        return h.solve(h.initial(47.))
    g=fit(d)
    g.report()
    print('uncertainty',samples(g.state,g.cov).std())
    for exp in good.exp:
        use=d.exp!=exp
        h=fit(d[use])
        p,cov,_=h.predict(d[~use].mjd.values,'W84')
        print('hold out',exp,project(d[~use][['ra','dec']].values,p[0]).round(4),'prediction sigma',np.sqrt(np.linalg.eigvalsh(cov)[0]).round(4))
    from astropy.time import Time
    dates=Time(['2019-02-27T05:00:00','2026-12-14T05:00:00']).mjd
    print(g.predict(dates,'W84')[:2])
    np.savez(DATA/'gct-refined.npz',state=g.state,cov=g.cov)
    return g
if __name__=='__main__':
    measure()
    merged()
