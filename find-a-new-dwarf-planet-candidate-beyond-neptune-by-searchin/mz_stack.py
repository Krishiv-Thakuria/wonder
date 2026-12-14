"""Evaluate the motion from two Rubin seasons in independent DECam images.

The primary scan uses only 2023 to choose the orbital displacement. Keep
other seasons separate and apply the identical grid to local controls.
"""
import time,argparse
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from scipy.interpolate import CubicSpline
from mz_images import subset,d,solution
from sky import AS,tdb,norm,observer,basis,vec,lonlat
from orbit import Fit
from pixels import mad,project
from decam_measure import measure
from second_stack import mode

grid=np.linspace(-3.,3.,2401)
off=np.mgrid[-10:11,-10:11].reshape(2,-1).T*3.1
off=np.vstack([[0.,0.],off[norm(off)>5.]])
def offsets(f,rows):
    # Choose the major direction in 2010 then integrate the displaced state.
    axis=mode(f)
    t=tdb(rows.mjd.values)
    obs=observer(rows.mjd.values,'W84')
    ref=basis(vec(rows.pred_ra.values,rows.pred_dec.values))
    out=[]
    p=np.linspace(-3.,3.,13)
    for s in p:
        u,_,_=f.evaluate(f.state+s*axis,t,obs)
        v=np.einsum('nij,nj->ni',ref,u)
        out.append(v[:,:2]*AS/v[:,2:])
    return CubicSpline(p,np.array(out))(grid).transpose(1,0,2)

def filtered(fr,xy):
    # Empirical stellar profile on a postage stamp. Fit a local constant sky.
    psf=fr.psf-fr.psf.mean()
    query=fr.pix(xy)
    mid=len(query)//2
    assert np.max(abs(query[mid]-[fr.x,fr.y]))<.1
    # Restrict the FFT to the actually needed rectangle.
    margin=195
    x0,y0=np.maximum(np.floor(query.min(axis=0)).astype(int)-margin,0)
    x1,y1=np.ceil(query.max(axis=0)).astype(int)+margin
    im=fr.im[y0:y1,x0:x1].copy()
    bad=(~np.isfinite(im))|(im==0)
    im-=np.nanmedian(im[~bad])
    im[bad]=0
    flux=fftconvolve(im,psf[::-1,::-1],mode='same')
    good=fftconvolve((~bad).astype(float),fr.psf,mode='same')>.97
    good[:15]=good[-15:]=good[:,:15]=good[:,-15:]=False
    bg=np.median(flux[good])
    noise=mad(flux[good])
    if not np.isfinite(noise) or noise<1.e-7:raise ValueError('invalid noise')
    loc=(query[None,:,:]-[x0,y0]+(off@fr.J)[:,None,:]).reshape(-1,2).T[::-1]
    v=map_coordinates((flux-bg)/noise,loc,order=1)
    v[map_coordinates(good.astype(float),loc,order=1)<.999]=np.nan
    return v.reshape(len(off),len(grid))

def scan(r,xy):
    p=d/(r.id+'.target.fits')
    fr=measure(r,return_frame=True,filename=p)
    z=filtered(fr,xy)
    n=np.isfinite(z[:,len(grid)//2]).sum()
    print('stars',fr.nstar,'test positions',n,'frozen',round(z[0,len(grid)//2],3),
          'largest',round(np.nanmax(z[0]),3),'along path at',grid[np.nanargmax(z[0])],flush=True)
    dest=d/(r.id+'.trace.npz')
    tmp=d/(r.id+'.tmp.npz')
    np.savez_compressed(tmp,grid=grid,disp=xy,z=z.astype('f4'))
    tmp.replace(dest)

def report(rows):
    stats=[]
    for r in rows.itertuples():
        p=d/(r.id+'.trace.npz')
        if not p.exists():continue
        v=np.load(p)
        stats.append((r.id[4:6],r.id[4:17],r.band,v['z']))
    if not stats:return
    yr,ids,band,values=zip(*stats)
    z=np.array(values)
    yr=np.array(yr)
    def stack(take):
        # Equal weight per exposure. Clip stationary tails in the same
        # way for the orbit and all 432 displaced paths.
        v=np.clip(z[take],-4.,5.)
        score=np.nansum(v,axis=0)/np.sqrt(len(v))
        return score
    zero=len(grid)//2
    pick=zero
    for y in ('23','25','21','19','all'):
        take=yr==y if y!='all' else yr!='-'
        if not take.any():continue
        s=stack(take)
        peak=np.argmax(s[0])
        if y=='23':pick=peak
        for k,t in [('frozen',zero),('from23',pick),('optimized',peak)]:
            probes=s[1:].max(axis=1) if k=='optimized' else s[1:,t]
            print(y,take.sum(),k,round(grid[t],5),round(s[0,t],3),
                  'controls >=',sum(probes>=s[0,t]),'/',len(probes),flush=True)
    print(pd.DataFrame(dict(id=ids,band=band,fixed=z[:,0,zero],at23=z[:,0,pick])).round(3).to_string(index=False))
    return grid[pick]

def watch(minutes):
    rows=subset()
    end=time.monotonic()+minutes*60
    xy=offsets(solution(),rows)
    tried=set()
    while True:
        changed=False
        for r in rows.itertuples():
            p=d/(r.id+'.target.fits')
            if not p.exists() or time.time()-p.stat().st_mtime<2:continue
            if (d/(r.id+'.trace.npz')).exists() or r.id in tried:continue
            tried.add(r.id)
            try:scan(r,xy[r.Index]);changed=True
            except Exception as e:print('skip',r.id,repr(e)[:145],flush=True)
            time.sleep(3)
        if changed:report(rows)
        if time.monotonic()>=end or all((d/(r.id+'.target.miss')).exists() or
                    (d/(r.id+'.trace.npz')).exists() for r in rows.itertuples()):break
        time.sleep(25)
    report(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    watch(p.parse_args().minutes)
