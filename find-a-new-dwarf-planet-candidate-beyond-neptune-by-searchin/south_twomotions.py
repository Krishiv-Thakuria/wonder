"""Select one SkyMapper position and two DECam motion groups in three different seasons."""
import parallax_sites as pa
import decam_motion as dm
from decam_hybrid import anchors
from skyfields import fields,file,get,filtered
from skyfit import prepare as sky_positions
from sky import vec,norm,AS
from survey_api import ROOT
from scipy.spatial import cKDTree
from pathlib import Path
import numpy as np,pandas as pd
import time,subprocess,ctypes as ct,json
base=ROOT/'twomotions'
cols=['id','code','mjd','ra','dec','V','lever','rms','vx','vy','S','source']
def stop():return (ROOT/'halt').exists() or (base/'stop').exists()
def catalog():
    base.mkdir(exist_ok=True)
    p=base/'motions.csv.gz'
    if p.exists():return pd.read_csv(p)
    d=dm.combined()
    d=d.assign(code='W84',source='split',id=d.id1+'+'+d.id2)
    q=anchors()
    q=q.assign(code='W84',source='group',S=q.sig)
    x=pd.concat([d[cols],q[cols]],ignore_index=True)
    x=x[x.S.gt(1.85)&x.V.between(15.5,23.66)&x.lever.gt(.045)].drop_duplicates('id')
    print('DECam',len(x),x.source.value_counts().to_dict(),flush=True)
    x.to_csv(p,index=False)
    return x
def layout():
    x=catalog()
    tree=cKDTree(vec(x.ra,x.dec))
    rows=[]
    for r in fields().itertuples():
        if stop():return
        p=filtered(r)
        if not file(p).exists():continue
        j=tree.query_ball_point(vec(r.ra,r.dec),(r.radius+3.0)*3600/AS)
        if len(j)<2:continue
        y=x.iloc[j]
        if np.ptp(y.mjd.to_numpy())<125:continue
        z=sky_positions(get(p))
        z=z[(z.mean_fwhm<4)&(z.nimaflags<8)&z.V.between(15.5,22.42)]
        if not len(z):continue
        z=z.assign(code='Q55',source='single',vx=0.,vy=0.,S=0.,lever=0.,rms=.22)
        d=pd.concat([y,z[cols]],ignore_index=True)
        d=d.sort_values(['mjd','id']).reset_index(drop=True)
        g=pa.prepare(d.assign(uid=d.id))
        w=base/str(r.tile)
        w.mkdir(exist_ok=True)
        g.to_csv(w/'input.csv.gz',index=False)
        n=len(y);s=len(z)
        count=n*(n-1)//2*s
        rows.append(dict(tile=r.tile,ra=r.ra,dec=r.dec,anchors=n,other=s,strong=sum(y.S>=3.),combinations=count))
        print(r.tile,n,s,count,flush=True)
    d=pd.DataFrame(rows).sort_values('combinations')
    d.to_csv(base/'layout.csv',index=False)
    print('total',len(d),d.combinations.sum(),'biggest',d.combinations.max(),flush=True)
if __name__=='__main__':layout()
