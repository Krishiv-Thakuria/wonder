"""Calibrate the broad CFHT images against local PS1 stars."""
import time,requests
from sky import DATA,vec,AS,norm,tdb,observer,planet,unit,dot,C
from forced import Frame
from pixels import mad
from astropy.io import fits
from scipy.spatial import cKDTree
import pandas as pd,numpy as np
from ps1 import model

def standards(ra,dec):
    p=DATA/('standards-%.3f-%.3f.csv'%(ra,dec))
    if not p.exists():
        names=['raMean','decMean','nDetections','gMeanPSFMag','rMeanPSFMag','iMeanPSFMag','rMeanKronMag','gMeanPSFMagErr','rMeanPSFMagErr','iMeanPSFMagErr']
        url='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv'
        q={'ra':ra,'dec':dec,'radius':.06,'nDetections.gte':6,'rMeanPSFMag.lt':21.5,'columns':'['+','.join(names)+']'}
        r=requests.get(url,params=q,timeout=100)
        r.raise_for_status()
        if 'raMean' not in r.text[:350]:raise ValueError(r.text[:150])
        p.write_bytes(r.content)
        time.sleep(4)
    d=pd.read_csv(p)
    # Only stellar profiles with measured g,r,i colours.
    d['g'],d['r'],d['i']=d.gMeanPSFMag,d.rMeanPSFMag,d.iMeanPSFMag
    use=(d.r-d.rMeanKronMag).between(-.16,.05)&(d.r.between(15.,21.))&(d.g-d.r).between(.15,1.35)&(d.r-d.i).between(-.1,.85)
    for b in 'gri':use&=d[b+'MeanPSFMagErr'].between(.0001,.06)
    return d[use].reset_index(drop=True)

def zp(fr,stars):
    # Same PSF and planar sky projection for every star and the target.
    from scipy.ndimage import map_coordinates
    d=fr.d
    dist,ids=cKDTree(vec(d.ra.values,d.dec.values)).query(vec(stars.raMean.values,stars.decMean.values))
    s=stars.copy()
    flux=[]
    for i in ids:
        q=d.iloc[i]
        x,y=round(q.x),round(q.y)
        cut=fr.cut(x,y)
        if cut.shape!=(441,) or q.sn<18 or q.peak>23000 or q.gaia<=0:
            flux.append(np.nan)
            continue
        grid=np.mgrid[-10:11,-10:11].reshape(2,-1)+np.array([[y-q.y],[x-q.x]])
        psf=fr.filter(map_coordinates(fr.pspline,grid+fr.n,prefilter=False))
        flux.append(cut@psf/(psf@psf))
    s['flux']=flux
    s=s[(dist*AS<.35)&(s.flux>0)]
    x=(s.g-s.r).values
    y=(s.r+2.5*np.log10(s.flux)).values
    # Fit colour with a local linear term and iteratively clip outliers.
    use=np.ones(len(x),bool)
    for i in range(4):
        if use.sum()<6:raise ValueError('too few calibration stars')
        slope,b=np.polyfit(x[use]-.7,y[use],1)
        dy=y-b-slope*(x-.7)
        scatter=mad(dy[use])
        use=abs(dy)<max(.06,3*scatter)
    return b,slope,scatter,int(use.sum()),np.median(y[use&(abs(x-.7)<.25)])

def geometry(t,f,code='T14'):
    # Light from the object, Sun and observer at the emission/reception times.
    T=tdb(t)
    o=observer(t,code)
    at=f.g.integrate(f.state,f.epoch,T.min()-4,T.max()+3)
    te=T
    for _ in range(4):
        obj=at(te)[:,:3]
        delta=norm(obj-o)
        te=T-delta/C
    sun=planet(te,10)
    angle=np.rad2deg(np.arccos(dot(unit(obj-sun),unit(obj-o))))
    return 5*np.log10(norm(obj-sun)*delta),angle

def calibrate():
    from cfht import field,ids
    from forced import center23
    f=model()
    cp=np.load(DATA/'cfht23.npz')
    d=pd.read_csv(DATA/'T14.csv')
    b=pd.read_csv(DATA/'measured.csv')
    out=[]
    for year,origin,center,ccd,exps in [(2016,field,(243.2392,-8.4321),'ccd16',ids),
                                       (2023,center23,center23,'ccd17',[2880160,2880169,2880173])]:
        stars=standards(*center)
        for exp in exps:
            name=f'{exp}_{ccd}'
            det=pd.read_csv(DATA/(name+'.csv'))
            if year==2016:
                row=b[b.exp==exp].iloc[0]
                pred=[row.ra,row.dec]
                shift=np.zeros(2)
            else:
                row=d[d.id==str(exp)+'p'].iloc[0]
                pred=[row.pred_ra,row.pred_dec]
                shift=cp['delta']
            with fits.open(DATA/f'{exp}p.fits') as hd:
                fr=Frame(hd[ccd],det,np.load(DATA/(name+'.npy')),origin,pred)
            b0,slope,scatter,n,local=zp(fr,stars)
            flux,err,sn=fr.measure(shift)
            out.append(dict(year=year,exp=exp,t=row.mjd,flux=flux,error=err,sn=sn,n=n,scatter=scatter,
                            zp=b0,slope=slope,local=local,r=b0-2.5*np.log10(flux),sigmar=1.086/sn))
    out=pd.DataFrame(out)
    out['modulus'],out['phase']=geometry(out.t.values,f)
    out['Hr']=out.r-out.modulus-.14*out.phase
    print(out.round(4).to_string(index=False))
    for year,s in out.groupby('year'):
        # Average flux with weights independent of the measured target
        # amplitudes. Report leave-one-exposure sensitivity as well.
        def estimate(gr,beta=.14,keep=None):
            scale=10**(-.4*(s.zp+s.slope*(gr-.7)-s.modulus-beta*s.phase))
            weight=(s.error*scale)**-2
            if keep is not None:weight=weight*keep
            flux=np.average(s.flux*scale,weights=weight)
            hr=-2.5*np.log10(flux)
            # Tonry et al. 2012 Table 6 stellar V-r_P1, approximate for reflected light.
            hv=hr+.005+.462*gr+.013*gr**2
            return hr,hv,1.086/(flux*np.sqrt(weight.sum()))
        hr,hv,err=estimate(.7)
        print(year,'Hr',hr,'formal noise',err,'local minus fitted zp',np.median(s.local-s.zp))
        print('H_V leave-one-out',[round(estimate(.7,keep=(s.exp!=exp))[1],3) for exp in s.exp])
        for gr in [.5,.7,.9]:
            for beta in [0.,.14,.25]:
                hr,hv,err=estimate(gr,beta)
                D=1329*10**(-hv/5)
                print('g-r',gr,'phase slope',beta,'H_V',round(hv,3),'D(.12)',round(D/np.sqrt(.12)),'pV at 400 km',round((D/400)**2,4))
    out.to_csv(DATA/'photometry.csv',index=False)
if __name__=='__main__':calibrate()
