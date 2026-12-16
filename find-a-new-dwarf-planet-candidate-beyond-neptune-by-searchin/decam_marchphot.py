"""Forced pixels for a known object, plus a test at the June position with no NSC entry."""
from decam_marchpixels import *
from decam_marchproof import pack,verify_rubin
from decam_pairpixels import expose
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from pathlib import Path
from pixels import mad
import legacy,shutil,tempfile,warnings,sys
def legacy_data():
    p=w/'pixels'
    for r in tracks().itertuples():
        if (ROOT/'halt').exists():break
        if r.expnum not in [827419,862941]:continue
        b=SimpleNamespace(name='visit'+str(r.expnum),mjd=r.mid,ra=r.ra0,dec=r.dec0)
        expose(p,b,146)
        time.sleep(65)
def freeze():
    p=w/'pixels'
    out=pack/'pixels'
    out.mkdir(exist_ok=True)
    for k in [820939,822865,827419]:
        if (p/f'{k}.fits').exists():shutil.copyfile(p/f'{k}.fits',out/f'{k}.fits')
    # Store numerical data and astrometric headers only. No archive extraction.
    for num in [862941,827419]:
        for r,h,a,t in legacy.frames(p/f'visit{num}.tgz'):
            if num==827419 and r['expnum']!=num:continue
            assert t is not None
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',FITSFixedWarning)
                hdr=WCS(h,naxis=2).to_header(relax=True).tostring(sep='\n',padding=False)
            keys=['expnum','ccdname','filter','mjd_obs','exptime','ccdzpt','fwhm']
            np.savez_compressed(out/f"{num}-{r['expnum']}.npz",image=a,psf=t,header=hdr,**{k:r[k] for k in keys})
def load(f):
    with np.load(f,allow_pickle=False) as a:
        r={k:a[k].item() for k in a.files if k not in ['header','image','psf']}
        return r,fits.Header.fromstring(a['header'].item(),sep='\n'),a['image'],a['psf']
def compare(p,r):
    rd=[r.ra0,r.dec0]
    results=[]
    points=[]
    dx,dy=np.mgrid[-48:49:3,-48:49:3]
    use=(np.hypot(dx,dy)>16)&(np.hypot(dx,dy)<=48)
    off=np.vstack([[0,0],np.c_[dx[use],dy[use]]])
    for f in sorted(p.glob(f'{r.expnum}-*.npz')):
        frame=load(f)
        b=legacy.score(frame,rd)
        if b is None:continue
        results.append(b)
        if b['band']=='g':
            z=legacy.score(frame,rd,off)
            points.append((b['exp'],z*b['err']*10**(.4*(22.5-b['cal']))))
    a=pd.DataFrame(results)
    assert a.exp.is_unique
    b=a[a.exp==r.expnum].iloc[0]
    assert abs(b.mjd-r.mid)<.00002
    print('Legacy',b.exp,b.band,'score',round(b.sn,4),'mag',round(b.mag,4),'rank',b.exceed,'of',b.n)
    if r.expnum!=862941:return
    print('other dates',len(a)-1,'peak',round(a[a.exp!=r.expnum].sn.max(),4))
    assert len(a)==16 and abs(b.sn-3.994)<.015 and b.exceed==13
    # The image orientations vary. Use a local comparison on each image,
    # keeping identical pixel offsets and sampling the same sky center.
    flux=dict(points)
    back=np.stack([flux[k] for k in flux if k!=r.expnum])
    resid=flux[r.expnum]-np.median(back,axis=0)
    good=resid[1:][np.isfinite(resid[1:])]
    print('g comparisons',len(back),'predicted flux',round(flux[r.expnum][0],5),
          'other median',round(np.median(back[:,0]),5),'excess',round(resid[0],5),
          'scaled',round((resid[0]-np.median(good))/mad(good),4),
          'at least as high',sum(good>=resid[0]),'of',len(good))
def verify(p):
    verify_rubin(p)
    fit(p)
    d=tracks(p)
    x=p/'pixels'
    for r in d.itertuples():
        if (x/f'{r.expnum}.fits').exists():
            h=fits.getheader(x/f'{r.expnum}.fits')
            assert abs(h['MJD']-r.mid)<2.e-6
            print('InstCal',h['CCDNUM'],sample(x,r))
        if r.expnum in (862941,827419):compare(x,r)
if __name__=='__main__':
    if '--live' in sys.argv:collect();legacy_data();freeze()
    if '--freeze' in sys.argv:freeze()
    with tempfile.TemporaryDirectory() as root:
        verify(shutil.copytree(pack,Path(root)/'test'))
