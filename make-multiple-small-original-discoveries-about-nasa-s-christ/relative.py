"""Same-author extraction check on Mon-21 using a local sky plane and Gaussian weights.

The target and comparison stars share each frame, so only ratios are needed.
No external magnitude calibration or aperture-photometry results enter this fit.
"""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from common import OUT,POSITIONS
from phaseframes import MANIFEST,IMAGE_DIR,image_url,fetch
from localgaia import survey
from blink import write_csv

TARGET="3326929672332619136"


def extract(img,h,stars):
    x,y=WCS(h).world_to_pixel_values(stars.ra.to_numpy(),stars.dec.to_numpy())
    dy,dx=np.mgrid[-10:11,-10:11]
    rows=[]
    sigma=h["SEEING"]/2.355
    for a,b in zip(x,y):
        j,i=int(round(b)),int(round(a))
        if i<10 or j<10 or i+10>=img.shape[1] or j+10>=img.shape[0]:
            rows.append([np.nan]*2)
            continue
        X,Y=dx+i-a,dy+j-b
        r2=X**2+Y**2
        z=img[j-10:j+11,i-10:i+11].astype(float)
        sky=(r2>=25)&(r2<=100)&np.isfinite(z)
        if sky.sum()<140 or not np.isfinite(z[r2<25]).all():
            rows.append([np.nan]*2)
            continue
        design=np.stack([np.ones_like(X),X,Y],axis=-1)
        for _ in range(3):
            p=np.linalg.lstsq(design[sky],z[sky],rcond=None)[0]
            residual=z-design@p
            scale=1.4826*np.median(abs(residual[sky]))
            sky&=abs(residual)<max(1.,3.*scale)
        scores=[]
        for width in [sigma,1.5]:
            w=np.exp(-r2/(2*width**2))
            mask=r2<25
            scores.append(np.sum(w[mask]*residual[mask])/np.sum(w[mask]**2))
        rows.append(scores)
    return np.array(rows)


def main():
    fetch()
    stars=survey().set_index("source_id")
    # Keep neighbors with adequate coverage across all seasons. The delta
    # column in the previous comparison table is deliberately never read.
    peers=pd.read_csv(OUT/"phase_peers.csv",dtype={"source_id":str},usecols=["source_id","year","radius"])
    counts=peers[peers.radius==2.5].groupby("source_id").year.nunique()
    stars=stars.loc[[TARGET,*counts[counts==3].index]].copy()
    stars.loc[TARGET,["ra","dec"]]=POSITIONS[21]
    z=pd.read_csv(MANIFEST)
    values=[]
    for row in z.itertuples():
        im,h=fits.getdata(IMAGE_DIR/image_url(row).split("/")[-1],header=True)
        values.append(extract(im,h,stars))
    cubes=np.array(values)
    measures=[]
    summary=[]
    for i,label in enumerate(["seeing","fixed"]):
        for year,d in z.groupby("year"):
            x=cubes[d.index,:,i]
            assert np.all(np.isfinite(x[:,0])) and (x[:,0]>0).all()
            ok=np.all(np.isfinite(x[:,1:])&(x[:,1:]>0),axis=0)
            refs=x[:,1:][:,ok]
            assert refs.shape[1]>=20
            model=np.median(refs/np.median(refs,axis=0),axis=1)
            f=x[:,0]/model
            f=f/np.median(f)
            high=d.group.to_numpy()=="high"
            hi,lo=f[high],f[~high]
            relative=x[:,0,None]/refs
            diffs=np.median(relative[high],axis=0)/np.median(relative[~high],axis=0)-1.
            summary.append(dict(year=year,weights=label,n_ref=refs.shape[1],
                                increase_pct=100*(np.median(hi)/np.median(lo)-1),
                                winning=(hi[:,None]>lo[None,:]).sum(),
                                positive_per_ref=(diffs>0).sum()))
            for t,a,b in zip(d.itertuples(),f,model):
                measures.append(dict(date=t.date,year=year,group=t.group,weights=label,
                                     normalized=a,ensemble=b))
    write_csv(measures,"relative_photometry")
    print(write_csv(summary,"relative_check").round(3).to_string(index=False))


if __name__=="__main__":
    main()
