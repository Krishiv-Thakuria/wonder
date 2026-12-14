"""Find high-cadence DECam patches in NSC DR2, south of the northern search."""
from survey_api import nsc, ROOT, write
import numpy as np
import pandas as pd
import time

def exposures():
    f=ROOT/'camera.csv.gz'
    if not f.exists():
        sql="""select ra,dec,mjd,glat,elat,expnum,exptime,nmeas,fwhm,depth95,depth10sig,exposure,filter
        from nsc_dr2.exposure where instrument='c4d' and dec < 5 and abs(elat)<40
        and exptime >= 25 and filter in ('r','i','g','z','VR')"""
        raw=nsc(' '.join(sql.split()))
        if not raw.startswith(b'ra,dec,mjd'):raise ValueError(raw[:150])
        print('exposures',raw.count(b'\n')-1)
        write(f,raw)
    return pd.read_csv(f)


def rank():
    """Rank sky patches solely by cadence, depth and proximity to ecliptic."""
    from sky import vec, norm, AS
    from scipy.spatial import cKDTree
    from survey_download import trial
    d=exposures()
    d=d[d.depth95.between(22.0,26.)&(d.fwhm<1.75)&(abs(d.glat)>7)&(d.dec<3)].copy()
    d=d.sort_values('mjd').reset_index(drop=True)
    sky=vec(d.ra,d.dec)
    grid=np.unique(np.round(d[['ra','dec']].values*2)/2,axis=0)
    centers=vec(*grid.T)
    tree=cKDTree(sky)
    output=[]
    t=d.mjd.values
    depth=d.depth95.values
    lat=d.elat.values
    gal=d.glat.values
    for r,ids in enumerate(tree.query_ball_point(centers,.83*3600/AS)):
        if len(ids)<14:continue
        days=np.unique(t[ids].astype(int))
        if len(days)<9:continue
        seq=np.arange(len(days))
        counts=np.searchsorted(days,days+92)-seq
        peak=counts.max()
        if peak<5:continue
        # Reward distributed coverage more than dense bursts on one night.
        window=np.searchsorted(days,days+105)
        width=days[window-1]-days
        quality=np.maximum(counts-3,0)**.65*np.minimum(width/26,1.)
        rate=quality.max()
        if rate<1:continue
        elat=np.median(lat[ids])
        if abs(elat)>25:continue
        score=(rate+np.mean(quality)+np.minimum(len(days),50)**.45)*(
            1.4*np.exp(-abs(elat)/6)+.6)*np.clip(np.median(depth[ids])-21.6,.7,2.25)
        output.append((r,score,len(ids),len(days),peak,elat,np.median(gal[ids]),np.median(depth[ids])))
    taken=[vec(ra,dec) for ra,dec,_ in trial]
    selected=[]
    for j,s,vis,n,peak,e,g,limit in sorted(output,key=lambda u:-u[1]):
        c=centers[j]
        if np.min(norm(np.array(taken)-c))*AS<1.42*3600:continue
        taken.append(c)
        selected.append(dict(tile=len(selected)+len(trial),ra=grid[j,0],dec=grid[j,1],radius=.86,
            score=s,visits=vis,nights=n,peak=peak,elat=e,glat=g,depth=limit))
        if len(selected)>=300:break
    a=pd.DataFrame(selected)
    a.to_csv(ROOT/'fields.csv',index=False)
    return a

if __name__=='__main__':
    d=exposures()
    print(len(d),'DECam exposures')
    a=rank()
    print('ranked',len(a))
    print(a.head(12).round(3).to_string(index=False))
