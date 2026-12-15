"""Search NSC individual measurements on dates excluded from the plane fit."""
from pathlib import Path
import argparse,time
import numpy as np,pandas as pd
from survey_repeat import fetch
from galactic_case import folder,cols,Fit,AS,vec,norm,filters,ROOT


def run(label,limit=0):
    w=folder/label
    d=pd.read_csv(w/'input.csv')
    a=pd.read_csv(w/'plane70-predictions.csv')
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=d.epoch.iloc[0],
          limits=(53000,62500)).solve(d.iloc[0][cols].values.astype(float))
    a=a[(a.sigma<1.5)&(a.sep<1.1)].copy()
    a['day']=a.mid.astype(int)
    if limit:
        best=a[a.sep<.99].groupby('day').agg(scans=('mid','size'),median=('margin','median'),sigma=('sigma','max'))
        selected=best.sort_values(['scans','median'],ascending=False).head(limit)
        print('selected',selected.round(3).to_string(),flush=True)
        a=a[a.day.isin(selected.index)]
    records=[]
    for j,g in a.groupby('day'):
        if (ROOT/'halt').exists():break
        x,y=g.ra0.mean(),g.dec0.mean()
        radius=(18+AS*norm(vec(g.ra0,g.dec0)-vec(x,y)).max())/3600
        print('request',j,len(g),round(radius*3600,2),flush=True)
        try:u=fetch(x,y,radius,g.mjd.min()-.001,g.mjd.max()+.001)
        except Exception as e:
            print('unavailable',j,str(e)[:130],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(25)
            continue
        for r in g.itertuples():
            p=u[abs(u.mjd-r.mjd)<.000006].copy()
            if not len(p):continue
            p['mid']=r.mid
            p['expnum']=r.expnum
            p['predicted']=d.V.median()-filters[r.filter]
            p['sigma']=r.sigma
            p['offset']=AS*norm(vec(p.ra,p.dec)-vec(r.ra0,r.dec0))
            p['margin']=r.margin
            records.append(p)
        if not records:continue
        z=pd.concat(records).sort_values('offset')
        z.to_csv(w/'individual.csv',index=False)
        print('visits',z.expnum.nunique(),'measurements',len(z),'close',sum(z.offset<1.5),'nearest',z.offset.min(),flush=True)
    if records:
        print(z[['measid','objectid','expnum','filter','offset','sigma','mag_auto','predicted','flags']].head(10).round(5).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',nargs='?',default='030-3824-26855')
    p.add_argument('--limit',type=int,default=0)
    args=p.parse_args()
    run(args.label,args.limit)
