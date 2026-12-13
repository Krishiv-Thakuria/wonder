"""A search along the DECam-only uncertainty axis and a disjoint time test."""
from second import folder,link
from sky import AS,vec,basis,tdb,observer,norm,lonlat,elements
from ps1_measure import filtered,mad,unproject
from ps1 import retrieve
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS,FITSFixedWarning
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates
import warnings,numpy as np,pandas as pd,argparse

def mode(f):
    t=np.array([55280.])
    v,du,_=f.evaluate(f.state,tdb(t),observer(t,'F51'))
    J=AS*basis(v[0])[:2]@du[0]
    val,axes=np.linalg.eigh(J@f.cov@J.T)
    axis=axes[:,-1]
    if axis[0]>0: axis=-axis
    return f.cov@J.T@axis/np.sqrt(val[-1])

def trajectory(f,times,grid):
    """Interpolate integrated trajectories, including nonlinear range effects."""
    axis=mode(f)
    t=tdb(times)
    obs=observer(times,'F51')
    v,_,_=f.evaluate(f.state,t,obs)
    ref=basis(v)
    offsets=[]
    sigma=np.arange(-3.,3.01,.5)
    for s in sigma:
        u,_,_=f.evaluate(f.state+axis*s,t,obs)
        p=np.einsum('nij,nj->ni',ref,u)
        offsets.append(AS*p[:,:2]/p[:,2:])
    return np.stack(lonlat(v),-1),CubicSpline(sigma,np.array(offsets))(grid).transpose(1,0,2)

def test_fields(f,rows,best):
    f0=f.state.copy()
    f.state=f0+best*mode(f)
    pred,_,_=f.predict(rows.mjd.values,'F51')
    f.state=f0
    for r,(x,y) in zip(rows.itertuples(),pred):
        try: print(retrieve(r._replace(pred_ra=x,pred_dec=y),480,folder).name,flush=True)
        except Exception as e: print('skipped',type(e),str(e)[:150])

def run(hold=False):
    f,_=link()
    rows=pd.read_csv(folder/'ps1.csv')
    rows=rows[(rows.badflag==0)&((rows.mjd<55927)==hold)]
    part='test' if hold else 'train'
    if hold:
        best=float((folder/'prediction.txt').read_text())
        test_fields(f,rows,best)
        grid=best+np.arange(-.20,.2001,.0025)
    else:
        grid=np.linspace(-3,3,601)
    measure(f,rows,folder,part,grid,{'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})

def measure(f,rows,folder,part,grid,mags):
    records=[]
    for r in rows.itertuples():
        p=folder/r.shortname
        if not p.exists():continue
        h=fits.getheader(p)
        t=Time(h['MJD-OBS'],format='mjd',scale=h['TIMESYS'].lower()).utc.mjd+h['EXPTIME']/172800.
        if abs(t-r.mjd)>.002: raise ValueError('time')
        records.append((r,t,h))
    rd,xy=trajectory(f,np.array([q[1] for q in records]),grid)
    off=np.mgrid[-10:11,-10:11].reshape(2,-1).T*2.5
    off=np.vstack([[0.,0.],off[norm(off)>5]])
    scores=[]
    stats=[]
    for (r,t,h),pos,centers in zip(records,rd,xy):
        sig=np.clip(h.get('CHIP.SEEING',5)/2.355,1.25,4.)
        out=filtered(fits.getdata(folder/r.shortname),sig)
        if out is None:continue
        field,good,noise=out
        # Use a single local transformation to map tangent-plane offsets to pixels.
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        p0,px,py=w.all_world2pix(unproject(np.array([[0.,0.],[1.,0.],[0.,1.]]),pos),0)
        coord=((off[:,None,:]+centers).reshape(-1,2)@np.array([px-p0,py-p0])+p0).T[::-1]
        z=map_coordinates(field,coord,order=1)
        z[map_coordinates(good.astype(float),coord,order=1)<.999]=np.nan
        mag=mags[r.filter]
        wt=10**(.4*(h['FPA.ZP']-mag))*h['EXPTIME']/noise
        if not 0<wt<25:continue
        scores.append(z.reshape(len(off),len(grid)))
        stats.append(dict(mjd=t,year=Time(t,format='mjd').datetime.year,band=r.filter,
                          weight=wt,noise=noise,seeing=sig))
    d=pd.DataFrame(stats)
    z=np.clip(np.array(scores),-4.,4.)
    weights=d.weight.values
    def stack(keep):
        w=weights[keep,None,None]
        den=np.sqrt(np.sum((np.isfinite(z[keep])*w)**2,axis=0))
        sums=np.nansum(z[keep]*w,axis=0)/np.maximum(.0001,den)
        return (sums-np.median(sums[1:],axis=0))/np.maximum(.1,mad(sums[1:],axis=0))
    score=stack(weights>0)
    peak=score[0].argmax()
    fixed=len(grid)//2
    print(part,len(records),'records',len(d),'useful frames',np.isfinite(z[:,0,fixed]).sum(),'at frozen prediction')
    print('fixed',grid[fixed],score[0,fixed],'controls >= fixed',sum(score[1:,fixed]>=score[0,fixed]),'/',len(score)-1)
    print('max',grid[peak],score[0,peak],'controls >= max',sum(score[1:].max(axis=1)>=score[0,peak]),'/',len(score)-1)
    print('elements at max',{k:round(float(v),5) for k,v in elements(f.state+grid[peak]*mode(f)).items()})
    if part=='train': (folder/'prediction.txt').write_text('%.8f\n'%grid[peak])
    d['fixed']=z[:,0,fixed]
    d['peak']=z[:,0,peak]
    for yr in sorted(d.year.unique()):
        use=(d.year==yr).values
        s=stack(use)
        print(yr,d.fixed[use].count(),'fixed',s[0,fixed],'at overall peak',s[0,peak],'local max at',grid[s[0].argmax()])
    print(d.groupby('band').agg({'fixed':['count','mean'],'peak':'mean','weight':'mean'}))
    d.to_csv(folder/(part+'.csv'),index=False)
    np.savez_compressed(folder/(part+'.npz'),grid=grid,offsets=off,stats=score,signal=z)

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--test',action='store_true')
    run(cli.parse_args().test)
