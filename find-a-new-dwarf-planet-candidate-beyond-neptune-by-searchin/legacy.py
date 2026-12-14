"""Check individual exposures from the Legacy Surveys DR10 web viewer.
Only FITS members are read. No unpacking or execution of remote files.
"""
import requests,tarfile,time,gzip,io,warnings
import pandas as pd,numpy as np
from sky import DATA,AS,vec,norm
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from scipy.ndimage import map_coordinates
from pixels import unproject,mad
from decam import subset

def request(tag,ra,dec,size=120):
    folder=DATA/'legacy'
    folder.mkdir(exist_ok=True)
    dst=folder/(tag+'.tgz')
    if not dst.exists():
        url='https://www.legacysurvey.org/viewer/exposures-tgz/'
        r=requests.get(url,params={'ra':round(ra,6),'dec':round(dec,6),'size':size,'layer':'ls-dr10'},timeout=200)
        r.raise_for_status()
        if not r.content.startswith(b'\x1f\x8b'):raise ValueError(r.text[:80])
        dst.write_bytes(r.content)
        time.sleep(8)
    return dst

def read_image(tar,m):
    if not m.isfile() or m.size>60000000:raise ValueError('invalid FITS entry')
    data=tar.extractfile(m).read()
    if m.name.endswith('.gz'):data=gzip.decompress(data)
    return fits.open(io.BytesIO(data),memmap=False)

def frames(tgz):
    with tarfile.open(tgz) as tar:
        members=tar.getmembers()
        ccd=next((m for m in members if m.name.endswith('survey-ccds-cutout.fits.gz')),None)
        if ccd is None:return
        with read_image(tar,ccd) as hd:
            for r in hd[1].data:
                name=r['image_filename'].split('/')[-1]
                im=next((m for m in members if m.name.endswith('/'+name)),None)
                if im is None:continue
                ps=next((m for m in members if m.name.endswith('/'+name.replace('_ooi_','-psfimg'))),None)
                with read_image(tar,im) as data:
                    if ps is not None:
                        with read_image(tar,ps) as h:
                            psf=h[0].data.astype(float)
                    else:psf=None
                    yield r,data[1].header,data[1].data.astype(float),psf

def score(frame,rd,controls=None):
    r,h,im,psf=frame
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(h,naxis=2)
    x,y=w.all_world2pix([rd],0,quiet=True)[0]
    n=9
    if min(x,y,im.shape[1]-1-x,im.shape[0]-1-y)<n+1:return None
    yy,xx=np.mgrid[-n:n+1,-n:n+1]
    X,Y=xx.ravel(),yy.ravel()
    # Fit the PSF with an independent local planar background.
    if psf is not None:
        kernel=map_coordinates(psf,[Y+round(y)-y+(psf.shape[0]-1)/2,X+round(x)-x+(psf.shape[1]-1)/2])
    else:
        kernel=np.exp(-.5*((X+round(x)-x)**2+(Y+round(y)-y)**2)/(r['fwhm']/2.355)**2)
        kernel/=kernel.sum()
    plane=np.linalg.qr(np.column_stack([np.ones(len(X)),X,Y]))[0]
    k=kernel-plane@(plane.T@kernel)
    k/=k@k
    c,d=np.mgrid[n:im.shape[0]-n:4,n:im.shape[1]-n:4].reshape(2,-1)
    ok=(c-y)**2+(d-x)**2>14**2
    c,d=np.r_[round(y),c[ok]],np.r_[round(x),d[ok]]
    cut=im[c[:,None]+Y,d[:,None]+X]
    vals=cut@k
    good=np.isfinite(vals)&(np.std(cut,axis=1)>0)
    other=vals[good&(np.arange(len(c))>0)]
    if len(other)<30 or not good[0] or mad(other)<=0:return None
    flux=vals[0]-np.median(other)
    err=mad(other)
    zp=r['ccdzpt']+2.5*np.log10(r['exptime'])
    if controls is not None:
        # Keep the same sub-pixel phase while translating the filter by
        # integer pixels. Sample the same detector offsets across visits.
        cx=round(x)+controls[:,0]
        cy=round(y)+controls[:,1]
        use=(cx>=n)&(cy>=n)&(cx<im.shape[1]-n)&(cy<im.shape[0]-n)
        vals=np.full(len(cx),np.nan)
        trial=im[cy[use,None]+Y,cx[use,None]+X]
        vals[use]=(trial@k-np.median(other))/err
        return vals
    return dict(exp=int(r['expnum']),chip=r['ccdname'],band=r['filter'],mjd=r['mjd_obs']+r['exptime']/172800.,
                sn=flux/err,flux=flux,err=err,cal=zp,mag=zp-2.5*np.log10(flux) if flux>0 else np.nan,
                n=len(other),exceed=sum(other>=vals[0]),x=x,y=y,model=psf is not None)

def check():
    table=[]
    for r in subset().itertuples():
        if r.band not in 'giz':continue
        tag=r.id.split('_ooi')[0]
        try:
            p=request(tag,r.pred_ra,r.pred_dec)
            for frame in frames(p):
                m=score(frame,[r.pred_ra,r.pred_dec])
                if not m:continue
                target=abs(m['mjd']-r.mjd)<.0002
                table.append(dict(tag=tag,target=target,**m))
                print(tag,m['exp'],m['band'],round(m['mjd'],4),'target' if target else 'background',round(m['sn'],2),round(m['mag'],2),m['model'],flush=True)
            if table:pd.DataFrame(table).to_csv(DATA/'legacy.csv',index=False)
        except Exception as e:print(tag,'skipped',repr(e)[:160],flush=True)
if __name__=='__main__':check()
