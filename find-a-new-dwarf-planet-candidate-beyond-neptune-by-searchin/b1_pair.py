"""Fixed-position and local background tests on the held 2017 pair."""
import argparse,warnings
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from astropy.wcs import WCS,FITSFixedWarning
from b1_archive import model,folder
from pixels import project,unproject,mad
from legacy import request,frames,score
from sky import norm,vec,AS
from orbit import Fit

targets=[669465,669466]


def wcs(frame):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        return WCS(frame[1],naxis=2)


def centroid(frame,center,base):
    row,header,image,psf=frame
    if psf is None:raise ValueError('missing PSF')
    w=wcs(frame)
    x0,y0=w.all_world2pix([center],0,quiet=True)[0]
    y,x=np.mgrid[-9:10,-9:10].reshape(2,-1)
    z=image[y+round(y0),x+round(x0)]
    def residual(par):
        flux,dx,dy,c,u,v=par
        prof=map_coordinates(psf,[y+round(y0)-y0-dy+(psf.shape[0]-1)/2,
                                  x+round(x0)-x0-dx+(psf.shape[1]-1)/2],order=3)
        return z-flux*prof-c-u*x-v*y
    # Test at the original coordinates before this unconstrained centroid fit.
    pars=np.array([base['flux'],0,0,np.median(z),0,0])
    sol=least_squares(residual,pars,bounds=([0,-5,-5,-np.inf,-np.inf,-np.inf],
            [np.inf,5,5,np.inf,np.inf,np.inf]),x_scale='jac')
    cov=np.linalg.inv(sol.jac.T@sol.jac)*mad(sol.fun)**2
    flux,dx,dy=sol.x[:3]
    rd=w.all_pix2world([[x0+dx,y0+dy]],0)[0]
    offset=project(rd[None],center)[0]
    return dict(ra=rd[0],dec=rd[1],east=offset[0],north=offset[1],
                pixel_dx=dx,pixel_dy=dy,formal_pix_sigma=np.sqrt(np.linalg.eigvalsh(cov[1:3,1:3])[-1]),
                fitmag=base['cal']-2.5*np.log10(flux))


def run():
    f=model()
    folder.mkdir(exist_ok=True,parents=True)
    # The one-arcsecond control grid oversamples the seeing. These
    # translated positions are correlated, so report ranks only.
    g=np.mgrid[-14:15,-14:15].reshape(2,-1).T
    g=g[(norm(g)>=4)&(norm(g)<=14)]
    held=pd.read_csv(folder/'earlyvisits.csv') if (folder/'earlyvisits.csv').exists() else pd.DataFrame({
        'expnum':targets,'mid':[57985.197539047935,57985.19911373187]})
    folder.mkdir(parents=True,exist_ok=True)
    records=[]
    controls=[]
    for exp in targets:
        r=held[held.expnum==exp].iloc[0]
        rd,c,_=f.predict(np.array([r.mid]),'W84')
        center=rd[0]
        path=request('b1-'+str(exp),*center,size=160)
        baseline=[]
        for frame in frames(path):
            item=score(frame,center)
            if item is None:continue
            if item['exp']==exp:chosen=frame
            elif abs(item['mjd']-r.mid)>.4:baseline.append(item['sn'])
        q=score(chosen,center)
        assert q['exp']==exp and abs(q['mjd']-r.mid)<.0002
        cen=centroid(chosen,center,q)
        offsets=unproject(g.astype(float),center)
        pixels=wcs(chosen).all_world2pix(offsets,0,quiet=True)
        shifts=np.rint(pixels-[q['x'],q['y']]).astype(int)
        vals=score(chosen,center,controls=shifts)
        controls.append(vals)
        rec=dict(**q,**cen,pred_ra=center[0],pred_dec=center[1],nother=len(baseline),
                 median_other=np.median(baseline),max_other=max(baseline))
        records.append(rec)
        print(exp,'fixed sn',round(q['sn'],3),'mag',round(q['mag'],3),'other nights',
              len(baseline),np.round([np.median(baseline),max(baseline)],3),
              'centroid',np.round([cen['east'],cen['north']],3),flush=True)
    d=pd.DataFrame(records)
    z=np.array(controls)
    joint=z.sum(0)/np.sqrt(2.)
    observed=d.sn.sum()/np.sqrt(2.)
    print('joint',observed,'other valid',sum(np.isfinite(joint)),'equal or larger',sum(joint>=observed),
          'both at least as high',sum((z>=d.sn.values[:,None]).all(0)),'max',np.nanmax(joint))
    delta=d[['east','north']].values
    print('centroid offset difference',norm(delta[1]-delta[0]))
    d.to_csv(folder/'pair.csv',index=False)
    pd.DataFrame(dict(dx=g[:,0],dy=g[:,1],r=z[0],g=z[1],joint=joint)).to_csv(folder/'pair-null.csv',index=False)
    # Check predictive power after using only the higher significance position.
    w=pd.read_csv('measurements/b1.csv')
    more=d.iloc[:1].copy()
    more['station']='W84'
    x=pd.concat([w,more],ignore_index=True)
    fit=Fit(x.mjd.values,x.station.values,x.ra.values,x.dec.values,.20,epoch=f.epoch,
            limits=(54000.,62500.)).solve(f.state)
    print('27 positions',fit.rms,'2017 residual',norm(fit.res[-1]),flush=True)
    v=fit.predict(d.mjd.values,'W84')[0]
    print('2017 g after r fit',norm(vec(*v[-1])-vec(d.ra.iloc[-1],d.dec.iloc[-1]))*AS)
    np.savez(folder/'r-only.npz',state=fit.state,cov=fit.cov,epoch=fit.epoch)


if __name__=='__main__':run()
