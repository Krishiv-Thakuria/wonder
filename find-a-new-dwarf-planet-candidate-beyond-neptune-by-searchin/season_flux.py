"""Sensitivity of held DECam images to a source at a predicted position."""
import argparse,warnings
import numpy as np
import pandas as pd
from astropy.wcs import WCS,FITSFixedWarning
from scipy.ndimage import map_coordinates
from season_images import outdir,model,request,frames,score
from pixels import unproject


def recover(tag,nsim=256,folder=outdir,fitted=None):
    rng=np.random.default_rng(38576)
    model_fit,d=model(tag) if fitted is None else fitted
    v=pd.read_csv(folder/(tag+'-legacy.csv'))
    pred=pd.read_csv(folder/'support'/(tag+'-pred.csv'))
    records=[]
    for a in v[v.target].drop_duplicates('exp').itertuples():
        r=pred.loc[pred.expnum==a.exp].iloc[0]
        xy=np.array([r.ra,r.dec])
        path=request('season-'+tag+'-'+str(a.exp),*xy,size=144)
        frame=next(g for g in frames(path) if g[0]['expnum']==a.exp)
        row,h,image,psf=frame
        if psf is None:continue
        if abs(r.mid-a.mjd)>.0002:raise ValueError('wrong exposure time')
        p,cov,_=model_fit.predict(np.array([r.mid]),'W84')
        np.testing.assert_allclose(p[0],xy,rtol=0.,atol=1.e-7)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        # Inject the supplied stellar profile, normalized to unit flux,
        # at a random position. Always score the original fixed coordinate.
        loc=rng.multivariate_normal(np.zeros(2),cov[0]+np.eye(2)*.15**2,nsim)
        centers=w.all_world2pix(unproject(loc,xy),0,quiet=True)
        cx,cy=np.rint([a.x,a.y]).astype(int)
        y,x=np.mgrid[cy-36:cy+37,cx-36:cx+37]
        if min(x.min(),y.min())<0 or x.max()>=image.shape[1] or y.max()>=image.shape[0]:
            print(a.exp,'cutout too small')
            continue
        f0=10**(.4*(a.cal-a.expected))
        values=[]
        for center in centers:
            iy=y-center[1]+(psf.shape[0]-1)*.5
            ix=x-center[0]+(psf.shape[1]-1)*.5
            src=map_coordinates(psf,[iy,ix],order=3)
            src=src/src.sum()
            signals=[]
            for dim in (0.,1.):
                z=image.copy()
                z[y,x]+=f0*10**(-.4*dim)*src
                test=score((row,h,z,psf),xy)
                signals.append(test['sn'])
            values.append(signals)
        values=np.array(values)
        rec=dict(exp=a.exp,band=a.band,expected=a.expected,observed=a.sn,n=nsim,
            nominal_gt5=sum(values[:,0]>5),dim_gt5=sum(values[:,1]>5),
            nominal_median=np.median(values[:,0]),dim_median=np.median(values[:,1]),
            dim_p05=np.quantile(values[:,1],.05),nominal_p05=np.quantile(values[:,0],.05))
        records.append(rec)
        print(a.exp,'actual',round(a.sn,2),'nominal and 1 mag fainter >5',
              rec['nominal_gt5'],rec['dim_gt5'],'of',nsim,'medians',
              np.round(np.median(values,axis=0),2),flush=True)
        pd.DataFrame(records).to_csv(folder/(tag+'-injections.csv'),index=False)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('tag')
    cli.add_argument('--trials',type=int,default=256)
    args=cli.parse_args()
    recover(args.tag,args.trials)
