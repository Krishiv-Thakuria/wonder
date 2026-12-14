"""Reject nights with a repeating PS1 neighbor, symmetrically across all paths."""
import time, requests
from io import BytesIO
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from pixels import project, mad
from sky import AS, vec, norm
from survey_api import ROOT,write

TABLES=Path(__file__).with_name('measurements')
TAGS=['2025_MA352','2025_MG352']


def read(tag,part):
    return pd.read_csv(TABLES/(tag+'-'+part+'.csv'))


def fetch(tag):
    folder=ROOT/'stars'
    folder.mkdir(parents=True,exist_ok=True)
    d=read(tag,'frames')
    for day,g in d.groupby('day'):
        dest=folder/f'{tag}-{day}.csv.gz'
        if dest.exists():continue
        q={'ra':g.pred_ra_deg.mean(),'dec':g.pred_dec_deg.mean(),'radius':45./3600.,
           'columns':'[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag]',
           'nDetections.gte':5,'pagesize':2000}
        try:
            r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv',
                           params=q,timeout=(30,120))
            r.raise_for_status()
            if b'raMean' not in r.content[:350]:raise ValueError('no CSV header')
            y=pd.read_csv(BytesIO(r.content))
            if not 0<len(y)<2000:raise ValueError('check field size')
            write(dest,r.content)
            print(tag,day,len(y),'objects',flush=True)
        except Exception as e:
            print('failed',tag,day,str(e)[:110],flush=True)
            if isinstance(e,requests.HTTPError) and e.response.status_code in [401,403,429]:
                return False
        time.sleep(10)
    return True


def nearest(tag):
    d=read(tag,'frames')
    q=read(tag,'fixed')
    off=q[['east','north']].to_numpy()
    results={}
    for day,g in d.groupby('day'):
        file=ROOT/'stars'/f'{tag}-{day}.csv.gz'
        if not file.exists():continue
        a=pd.read_csv(file)
        stars=a[['raMean','decMean']].to_numpy()
        pts=g[['pred_ra_deg','pred_dec_deg']].to_numpy()
        # All translated points must lie at least three arcseconds from
        # the query boundary so the largest stellar veto is complete.
        center=pts.mean(axis=0)
        assert norm(project(pts,center)).max()+norm(off).max()+3<45
        best=np.full(len(off),np.inf)
        for point in pts:
            offsets=project(stars,point)
            dist=norm(offsets[None,:,:]-off[:,None,:])
            best=np.minimum(best,np.min(dist,axis=1))
        results[str(day)]=best
        if best[0]<3:
            u=vec(*pts.T)
            v=vec(*stars.T)
            sep=AS*norm(u[:,None,:]-v[None,:,:])
            row=a.iloc[sep.min(axis=0).argmin()]
            print(tag,day,'neighbor',round(best[0],3),'detections',int(row.nDetections),
                  'r',round(row.rMeanPSFMag,3),'mean flux',round(g.fixed.mean(),3))
    return pd.DataFrame(results),off


def evaluate(tag,frozen=False,export=False):
    filename=TABLES/(tag+'-mask.csv')
    if frozen:
        masks=pd.read_csv(filename)
        off=masks[['east','north']].to_numpy()
        distances=masks.drop(columns=['east','north'])
    else:
        distances,off=nearest(tag)
        if export:
            # Number of veto radii the point clears, from 0 to 3.
            masks=pd.DataFrame(off,columns=['east','north'])
            for day in distances:
                masks[day]=np.searchsorted([1.5,2.,3.],distances[day],side='right')
            masks.to_csv(filename,index=False)
    print(tag,'covered',len(distances.columns),'of',read(tag,'frames').day.nunique())
    if not len(distances.columns):return
    if not frozen:distances.to_csv(ROOT/'stars'/(tag+'-separations.csv'),index=False)
    for part in ['fixed','motion']:
        a=read(tag,part)
        np.testing.assert_allclose(a[['east','north']],off)
        days=[day for day in a.columns[2:] if day in distances]
        for index,radius in enumerate([0.,1.5,2.,3.]):
            z=a[days].to_numpy()
            z[distances[days].to_numpy()<(index if frozen else radius)]=np.nan
            # Restrict to target-clean nights. A control needs >=80% of
            # those same days and must itself pass the same neighbor cut.
            z=z[:,np.isfinite(z[0])]
            valid=np.isfinite(z).sum(axis=1)>=.8*z.shape[1]
            vals=np.nanmean(z[valid],axis=1)
            if len(vals)<3:continue
            score=(vals[0]-np.median(vals[1:]))/mad(vals[1:])
            print(tag,part,radius,'positive',sum(z[0]>0),'of',z.shape[1],
                  'mean',round(vals[0],3),'score',round(score,3),
                  'at least as high',sum(vals[1:]>=vals[0]),'/',len(vals)-1)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--export',action='store_true')
    args=p.parse_args()
    for target in TAGS:
        if args.fetch and not fetch(target):break
        evaluate(target,args.frozen,args.export)
