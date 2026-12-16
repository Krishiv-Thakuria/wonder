"""Measure both 2015 locations on each independently verified DECam exposure."""
from decam_fp35image import *
from scipy.optimize import least_squares
from decam_fp35 import verify,Fit
from sky import basis
from pathlib import Path
packet=Path('measurements/fp35/independent')

def centroid(im,x,y,sigma):
    # Circular Moffat profile on a sloping sky with fixed wing exponent.
    i,j=int(round(x)),int(round(y))
    cut=im[j-9:j+10,i-9:i+10]
    assert cut.shape==(19,19) and np.isfinite(cut).all()
    Y,X=np.indices(cut.shape)
    X=X+i-9-x
    Y=Y+j-9-y
    sky=np.median(cut)
    rms=mad((cut-sky).ravel())
    beta=3.5
    radius=2*np.sqrt(2**(1/beta)-1)
    def fun(p):
        dx,dy,amplitude,width,z,u,v=p
        sq=((X-dx)**2+(Y-dy)**2)/(width/radius)**2
        return ((z+u*X+v*Y+amplitude*(1+sq)**(-beta)-cut)/rms).ravel()
    result=least_squares(fun,[0.,0.,np.max(cut)-sky,2.355*sigma,sky,0.,0.],loss='soft_l1',x_scale='jac',
        bounds=([-4.,-4.,0.,1.,-np.inf,-np.inf,-np.inf],[4.,4.,np.inf,10.,np.inf,np.inf,np.inf]))
    assert result.success
    dx,dy,amp,width=result.x[:4]
    return x+dx,y+dy,amp,width,rms

def inspect(r,positions,name):
    with fits.open(name) as hd:
        hdr=hd[0].header
        assert hdr['MD5OK'] and hd[0].verify_checksum()==1 and hd[0].verify_datasum()==1
        assert hdr['EXPNUM']==r.expnum and hdr['RAWCHECK']=='0xffffffff'
        astrometry=WCS(hdr,naxis=2)
        im=hd[0].data.astype(float)
    sigma=r.fwhm/.263/2.355
    x,y=astrometry.all_world2pix(positions[[0]],0,quiet=True)[0]
    cx,cy,amp,width,rms=centroid(im,x,y,sigma)
    ra,dec=astrometry.all_pix2world([[cx,cy]],0)[0]
    scores=[]
    for pos in positions:
        row=pd.Series(dict(expnum=r.expnum,fwhm=r.fwhm,ra0=pos[0],dec0=pos[1]))
        scores.append(score(name,row))
    gap=AS*norm(vec(ra,dec)-vec(*positions[0]))
    print('centroid',r.expnum,'gap',gap,'width',width*.263,'peak / background rms',amp/rms,flush=True)
    meta=dict(expnum=r.expnum,mid=r.mid,ra=ra,dec=dec,forecastra=positions[0,0],forecastdec=positions[0,1],
        sep=gap,peak=amp,rms=rms,fwhm=width*.263,md5=hdr['ARCHIVE'],sha256=hdr['FULLSHA'],
        chipsha=hdr['SHA256'],raw=hdr['RAWCHECK'],astropy=hdr['EXTCHECK'],chip=hdr['CCDNUM'])
    return meta,np.array(scores)

def freeze(path=folder):
    d=pd.read_csv(path/'forecast.csv').sort_values('mid').reset_index(drop=True)
    joint,_=verify()
    coord,cov,_=joint.predict(d.mid,'W84')
    assert len(d)==2
    meta=[];scores=[]
    for j,r in enumerate(d.itertuples()):
        m,a=inspect(r,coord[[j,1-j]],path/f'full-{r.expnum}.fits')
        meta.append(m)
        scores.append(a)
    packet.mkdir(exist_ok=True,parents=True)
    d.to_csv(packet/'forecast.csv',index=False)
    pd.DataFrame(meta).to_csv(packet/'centers.csv',index=False)
    result=pd.DataFrame(controls(),columns=['east','north'])
    for r,a in zip(d.itertuples(),scores):
        for k,key in enumerate(['predicted','opposite']):result[f'{key}_{r.expnum}']=a[k]
    result.to_csv(packet/'offsets.csv.gz',index=False)

def compare():
    a=pd.read_csv(packet/'centers.csv')
    joint,original=verify()
    pred=joint.predict(a.mid,'W84')[0]
    u=vec(*pred.T)
    v=vec(a.ra,a.dec)
    np.testing.assert_allclose(AS*norm(u-v),a.sep,atol=.0001)
    axes=basis(u[0])[:2]
    motion=AS*axes@(u[1]-u[0])
    observed=AS*axes@(v[1]-v[0])
    z=pd.read_csv(packet/'offsets.csv.gz')
    np.testing.assert_allclose(z[['east','north']],controls())
    p=z.filter(regex='^predicted').to_numpy()
    q=z.filter(regex='^opposite').to_numpy()
    contrast=np.min(p-q,axis=1)
    print('predicted, measured displacement',motion,observed,'error',norm(motion-observed))
    print('target',p[0],'swapped',q[0],'control matches',sum(contrast[1:]>=contrast[0]),len(p)-1)
    print(a[['expnum','sep','fwhm','chip','raw','astropy']].round(4))
    xx=pd.concat([original,a.assign(mjd=a.mid,code='W84',sig=.2,year=2015)],ignore_index=True)
    assert set(xx.year)=={2013,2014,2015,2019,2026}
    def fit(y):
        return Fit(y.mjd,y.code.to_numpy(),y.ra,y.dec,y.sig,epoch=joint.epoch,limits=(55000.,62000.)).solve(joint.state)
    f=fit(xx)
    print('combined',len(xx),'RMS',f.rms,'max residual',max(norm(f.res)))
    early=fit(xx[xx.year!=2026])
    rubin=xx[xx.year==2026]
    u,cov,_=early.predict(rubin.mjd.to_numpy(),rubin.code.to_numpy())
    gap=AS*norm(vec(*u.T)-vec(rubin.ra,rubin.dec))
    print('DECam only -> Rubin max',max(gap),'formal major axis max',np.sqrt(np.linalg.eigvalsh(cov)[:,-1]).max())
    return a

if __name__=='__main__':
    import sys
    if '--fetch' in sys.argv:
        folder.mkdir(exist_ok=True,parents=True)
        for r in pd.read_csv(packet/'forecast.csv').itertuples():
            if (ROOT/'halt').exists():raise SystemExit
            fetch(r,folder)
    if '--freeze' in sys.argv:freeze()
    compare()
