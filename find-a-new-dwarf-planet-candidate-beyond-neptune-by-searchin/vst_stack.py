"""Test VST orbits on independent PS1 nights using translated tracks and planted stars."""
from vst_warps import *
from ps1_measure import filtered
from pixels import mad,unproject
from sky import AS,basis,vec,tdb,observer
from scipy.ndimage import map_coordinates
from astropy.wcs import WCS,FITSFixedWarning
from astropy.io import fits
from pathlib import Path
import warnings,hashlib

# Units are arcseconds on the tangent plane. Every orbit has the same
# number and spacing of translated trials at every epoch.
shifts=np.mgrid[-6:7,-6:7].reshape(2,-1).T*2.35
shifts=np.vstack([[0.,0.],shifts[np.linalg.norm(shifts,axis=1)>4.4]])
color={'g':-.45,'r':.31,'i':.58,'z':.70}
vref={0:21.85,666:22.10,613:22.60,619:22.60,635:22.60}

def tracks(g,times):
    t=tdb(times)
    v,j,_=g.evaluate(g.state,t,observer(times,'F51'))
    J=AS*np.einsum('nij,njk->nik',basis(v)[:,:2],j)
    rng=np.random.default_rng(8813)
    dev=rng.normal(size=(64,6))@np.linalg.cholesky(g.cov).T
    d=np.einsum('tij,kj->tki',J,np.vstack([np.zeros(6),dev]))
    from sky import lonlat
    return np.stack(lonlat(v),axis=1),d

def time_of(path):
    h=fits.getheader(path)
    return Time(h['MJD-OBS'],format='mjd',scale=h['TIMESYS'].lower()).utc.mjd+h['EXPTIME']/172800.

def flux_at(img,xy,s):
    field,good,err=filtered(img,s)
    pixel=xy.reshape(-1,2).T[::-1]
    f=map_coordinates(field,pixel,order=1)
    flag=map_coordinates(good.astype(float),pixel,order=1)
    f[flag<.998]=np.nan
    return f.reshape(xy.shape[:-1]),err

def plant(img,p,s,flux):
    y,x=np.indices(img.shape)
    g=np.exp(-.5*((x-p[0])**2+(y-p[1])**2)/s**2)
    if g.sum()<.1:raise ValueError('out of frame')
    return img+g*(flux/g.sum())

def experiment(key,limit,nsim=24,plan=None,save=True):
    path,g=orbit(key)
    if plan is None:plan=pd.read_csv(path/'ordered.csv').head(limit)
    # Use one predetermined exposure per night, even if flagged pixels
    # later make the chosen visit unusable.
    plan=plan[plan.order==0]
    d=plan[plan.shortname.apply(lambda s:(path/s).exists())].copy()
    if not len(d):return
    d['time']=[time_of(path/r.shortname) for r in d.itertuples()]
    assert (abs(d.time-d.mjd)<.002).all()
    pos,delta=tracks(g,d.time.to_numpy())
    assert len(pos)==len(d)
    stats=[]
    scores=[]
    inj=[]
    rng=np.random.default_rng(393)
    pick=rng.choice(np.arange(1,len(shifts)),nsim,replace=False)
    for i,r in enumerate(d.itertuples()):
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        src=path/r.shortname
        h=fits.getheader(src)
        img=fits.getdata(src).astype(float)
        s=np.clip(h.get('CHIP.SEEING',5.)/2.355,1.25,4.)
        if not np.isfinite(s) or filtered(img,s) is None:continue
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        p0,px,py=w.all_world2pix(unproject(np.eye(3,2)[[2,0,1]],pos[i]),0)
        matrix=np.stack([px-p0,py-p0])
        xy=p0+(shifts[:,None,:]+delta[i])@matrix
        vals,noise=flux_at(img,xy,s)
        if not np.isfinite(vals[0,0]):continue
        mag=vref[key]-color[r.filter]
        flux=10**(.4*(h['FPA.ZP']-mag))*h['EXPTIME']
        if not np.isfinite(flux) or not 0.<flux/noise<200.:continue
        row=dict(key=key,shortname=r.shortname,filename=r.filename,ra=r.pred_ra,dec=r.pred_dec,
             utc=r.time,band=r.filter,zp=h['FPA.ZP'],exptime=h['EXPTIME'],seeing=s*2.355,noise=noise,
             mag=mag,flux=flux,weight=min(4.,flux/noise),x=p0[0],y=p0[1],sigma=r.sigmax,
             nominal=vals[0,0],controls=int(np.isfinite(vals[:,0]).sum()-1),
             sha256=hashlib.sha256(src.read_bytes()).hexdigest())
        stats.append(row)
        scores.append(vals)
        sim=[]
        for idx in pick:
            # A single point source at a known offset, reduced again
            # through the background subtraction and all track trials.
            fake=plant(img,xy[idx,0],s,flux)
            out=flux_at(fake,xy[idx],s)[0]
            sim.append(out)
        inj.append(sim)
    if not stats:return
    t=pd.DataFrame(stats)
    b=np.asarray(scores)
    c=np.asarray(inj)
    print('valid',key,len(t),'of',len(d),'visits',flush=True)
    if save:
        t.to_csv(path/'measured.csv',index=False)
        np.savez_compressed(path/'scores.npz',z=b.astype('f4'),planted=c.astype('f4'),pick=pick)
    return t,b,c,pick

def stacks(x,w):
    v=np.clip(x,-4.,4.)
    w=np.asarray(w)[:,None,None]
    den=np.sqrt(np.sum(np.isfinite(v)*w*w,axis=0))
    out=np.nansum(v*w,axis=0)/np.maximum(den,1.e-8)
    out[den<.72*np.sqrt(np.sum(w*w))]=np.nan
    return out

def report(key,d,z,c,pick):
    wt=d.weight.to_numpy()
    b=stacks(z,wt)
    ctrl=b[1:,0]
    center=np.nanmedian(ctrl)
    scale=mad(ctrl[np.isfinite(ctrl)])
    if scale<=1.e-5:return
    a=(b-center)/scale
    def peak(q):return np.max(np.where(np.isfinite(q),q,-np.inf),axis=1)
    top=peak(a)
    scores=(stacks(c,wt)-center)/scale
    valid=np.isfinite(scores[:,0])
    print(key,'days',len(d),'max sigma',round(max(d.sigma),3),'control median and scatter',round(center,3),round(scale,3),
          'nominal',round(a[0,0],3),'peak',round(top[0],3),'offset peaks >=',sum(top[1:]>=top[0]),'of',sum(np.isfinite(top[1:])),flush=True)
    print('injections',sum(scores[:,0]>5),'of',sum(valid),'median',round(np.nanmedian(scores[:,0]),2),
          'blank',sum(a[pick,0]>5),'of',sum(np.isfinite(a[pick,0])),flush=True)
    print('fixed at alternating ranks',np.round([stacks(z[k::2],wt[k::2])[0,0] for k in [0,1]],3),flush=True)
    return a,scores

def load(key):
    path=orbit(key)[0]
    d=pd.read_csv(path/'measured.csv')
    with np.load(path/'scores.npz',allow_pickle=False) as f:
        return d,f['z'],f['planted'],f['pick']

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',type=int,nargs='+')
    p.add_argument('--limit',type=int,default=30)
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    for k in a.keys:
        r=load(k) if a.replay else experiment(k,a.limit)
        if r is not None:report(k,*r)
