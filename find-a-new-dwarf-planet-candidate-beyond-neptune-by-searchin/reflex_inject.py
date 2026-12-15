"""Measure fixed positions and recover artificial stars in Legacy Surveys visits."""
from reflex_pixels import *
from astropy.wcs import WCS,FITSFixedWarning
from astropy.io import fits
from scipy.ndimage import map_coordinates
import warnings
from pathlib import Path
store=Path('measurements')
def freeze(k,j,number):
    w=dest/f'{k:02d}'
    p=pd.read_csv(w/'plan.csv')
    y=next(p[(p.trial==j)&(p.expnum==number)].itertuples())
    path=DATA/'legacy'/(tag(k,y)+'.tgz')
    f=next(f for f in frames(path) if int(f[0]['expnum'])==number)
    r,h,im,psf=f
    assert psf is not None
    row={i:r[i] for i in ['expnum','ccdname','filter','mjd_obs','exptime','ccdzpt','fwhm']}
    np.savez_compressed(store/(tag(k,y)+'.npz'),header=h.tostring(),im=im,psf=psf,**row)
def read(path):
    with np.load(path,allow_pickle=False) as z:
        h=fits.Header.fromstring(z['header'].item())
        row={k:z[k].item() for k in z if k not in ('header','psf','im')}
        return row,h,z['im'],z['psf']
def calibrate(frame,rd,expected_mag,seed=781235):
    r,h,im,psf=frame
    report=score(frame,rd)
    x,y=report['x'],report['y']
    flux=10**(.4*(report['cal']-expected_mag))
    im=im.astype(float)
    # Each injection starts from the observed background again. Keep
    # the target subpixel phase and avoid edges and the central region.
    grid=np.mgrid[-32:33:6,-32:33:6].reshape(2,-1).T
    pts=grid[norm(grid)>14]
    rng=np.random.default_rng(seed)
    pts=pts[rng.permutation(len(pts))[:80]]
    yy,xx=np.indices(im.shape)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(h,naxis=2)
    units=[]
    for i,j in pts:
        cx,cy=x+i,y+j
        if min(cx,cy,im.shape[1]-cx,im.shape[0]-cy)<11:continue
        pos=w.all_pix2world([[cx,cy]],0)[0]
        kernel=map_coordinates(psf,[yy-cy+(psf.shape[0]-1)/2,xx-cx+(psf.shape[1]-1)/2],order=3)
        values=[score(frame,pos)['sn']]
        for scale in (1.,10**(-.4*.5)):
            injected=im+kernel*flux*scale/kernel.sum()
            values.append(score((r,h,injected,psf),pos)['sn'])
        units.append(values)
    near=[]
    for dx,dy in np.mgrid[-3:4,-3:4].reshape(2,-1).T:
        if dx**2+dy**2>9:continue
        pos=w.all_pix2world([[x+dx,y+dy]],0)[0]
        near.append(score(frame,pos)['sn'])
    z=np.asarray(units)
    print('image',r['expnum'],'score',report['sn'],'peak within 3 pixels',max(near),
        'expected',flux/report['err'],'injections',len(z),'above 5',np.sum(z>=5,axis=0),
        'medians',np.median(z,axis=0),flush=True)
    return report,z
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('k',type=int)
    p.add_argument('j',type=int)
    p.add_argument('n',type=int)
    a=p.parse_args()
    freeze(a.k,a.j,a.n)
    t=pd.read_csv(dest/f'{a.k:02d}'/'plan.csv')
    r=next(t[(t.trial==a.j)&(t.expnum==a.n)].itertuples())
    frame=read(store/(tag(a.k,r)+'.npz'))
    calibrate(frame,[r.ra0,r.dec0],r.depth95-r.margin)
