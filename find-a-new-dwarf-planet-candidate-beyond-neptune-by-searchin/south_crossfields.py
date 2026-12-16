"""Prepare independent, time-resolved DECam and SkyMapper positions by field."""
from sky_joint import *
from survey_download import fields as camera_fields
from survey_match import prepare as nsc_prepare
from survey_api import ROOT
from north_fields import all_visits
from scipy.spatial import cKDTree
from pathlib import Path
area=ROOT/'southern-mix'
cols=['id','mjd','ra','dec','V','code','field','filter','sigma','sharp','flags']

def south():
    p=area/'australia.csv.gz'
    if p.exists():return pd.read_csv(p)
    pieces=[]
    for r in fields().itertuples():
        if stop():return
        q=filtered(r)
        if not file(q).exists():continue
        d=prepare(get(q))
        d=d[(d.V>16.1)&(d.V<22.15)&(d.mean_fwhm<4.)&(d.nimaflags<8)].copy()
        d['field']=r.tile
        d['filter']='mix'
        d['code']=site
        d['sigma']=.23
        d['sharp']=d.class_star
        pieces.append(d[cols])
    x=pd.concat(pieces,ignore_index=True).drop_duplicates('id')
    x.to_csv(p,index=False,compression=dict(method='gzip',compresslevel=3))
    print('SkyMapper',len(pieces),len(x),'nights',x.mjd.astype(int).nunique(),flush=True)
    return x
def chile(i,ex):
    p=area/f'w84-{i:04d}.csv.gz'
    if p.exists():return pd.read_csv(p)
    a=pd.read_csv(ROOT/'fields'/f'{i:04d}.csv.gz')
    z=nsc_prepare(a[a.mag<23.24],ex,wide=True)
    z=z[z.V.between(16.1,23.12)&(z.err<.15)&(z.fwhm<2.4)&(z.bsemi>.58*z.asemi)].copy()
    z['field']=i
    z['sigma']=np.hypot(.095,.5*(z.raerr+z.decerr)).clip(.13,.36)
    z['sharp']=z.class_star
    z['code']='W84'
    z=z[cols].drop_duplicates('id')
    z.to_csv(p,index=False,compression=dict(method='gzip',compresslevel=3))
    return z
def possible():
    return [(i,r) for i,r in camera_fields() if (ROOT/'fields'/f'{i:04d}.csv.gz').exists()]
def buildtables():
    area.mkdir(exist_ok=True)
    d=south()
    if d is None:return
    tree=cKDTree(vec(d.ra,d.dec))
    ex=all_visits()
    rows=[]
    for i,r in possible():
        if stop() or (area/'stop').exists():break
        ids=tree.query_ball_point(vec(*r[:2]),3600.*(r[2]+4.2)/AS)
        if not len(ids):continue
        a=chile(i,ex)
        if not len(a):continue
        v=d.iloc[ids]
        s=AS*norm(vec(v.ra,v.dec)-vec(*r[:2]))/3600.
        row=dict(field=i,ra=r[0],dec=r[1],size=r[2],ns=len(v),nw=len(a),overlap=int((s<r[2]).sum()),
                 bright=int((a.V<21.95).sum()),clean=int(((a.V<22.45)&(a.sharp>.55)&(a['flags']==0)).sum()),
                 good=int(((v.sharp>.55)&(v['flags']==0)).sum()))
        print(i,len(a),len(v),row['clean'],row['good'],row['overlap'],flush=True)
        rows.append(row)
        if sum(f.stat().st_size for f in area.glob('*.gz'))>155e6:break
    z=pd.DataFrame(rows)
    z.to_csv(area/'fields.csv',index=False)
    print('fields',len(z),'total',z[['ns','nw','bright','clean','good','overlap']].sum().to_dict())
if __name__=='__main__':buildtables()
