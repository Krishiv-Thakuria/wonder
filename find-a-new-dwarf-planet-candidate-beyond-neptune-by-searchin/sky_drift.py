"""Resolve individual SkyMapper DR4 exposures for short-lived master-table sources."""
from skyfields import get,file,root,fields,filtered,DATA,site
from skyfit import prepare
from sky import vec,basis,unit,norm,AS,SYSTEM,observer,tdb
import numpy as np,pandas as pd
import requests,time,hashlib
from pathlib import Path
drift=root/'drift'

def shortlist():
    rows=[]
    for r in fields().itertuples():
        q=filtered(r)
        if not file(q).exists():continue
        a=get(q)
        b=prepare(a)
        b=b[(b.ngood>=2)&(b.rms_epoch>.006)&b.V.between(16.,22.4)].copy()
        if not len(b):continue
        b['tile']=r.tile
        rows.append(b)
    t=pd.concat(rows).drop_duplicates('object_id').reset_index(drop=True)
    t['quality']=np.log1p(t.ngood)+.65*(t.nimaflags==0)+.55*t.class_star.fillna(0)+.4*(t['flags']==0)-.4*np.maximum(0.,t.mean_fwhm-2.5)
    d=t.sort_values(['quality','object_id'],ascending=[False,True])
    print('short entries',len(t),'fields',t.tile.nunique(),'high multiplicity',sum(t.ngood>2),flush=True)
    print(t.groupby('ngood').size().head(12).to_dict(),flush=True)
    return d

def sql(b):
    assert b.object_id.is_unique
    ids=','.join(str(int(v)) for v in sorted(b.object_id))
    return ('SELECT p.object_id,p.image_id,p.ra_img,p.decl_img,p.mag_psf,p.e_mag_psf,p.flags,p.filter,p.img_qual,i.date,i.exp_time '
            'FROM dr4.photometry AS p JOIN dr4.images AS i ON i.image_id=p.image_id WHERE p.object_id IN ('+ids+')')
def stop():return (root/'stop').exists() or (drift/'stop').exists() or (DATA/'epoch'/'halt').exists()
def batches(d,size):
    for j in range(0,len(d),size):
        b=d.iloc[j:j+size]
        yield j,b,sql(b)
def grouped(d,size=68):
    # Keep initial blocks intact, group later lookups for index locality.
    yield from list(batches(d.iloc[:224],112))
    rest=d.iloc[224:].copy()
    rest["block"]=np.arange(len(rest))//(size*28)
    rest=rest.sort_values(["block","object_id"])
    for j,b,q in batches(rest,size):
        yield 224+j,b,q
def live(size=68,minutes=565):
    drift.mkdir(exist_ok=True)
    p=drift/'selection.csv.gz'
    if not p.exists():shortlist().to_csv(p,index=False)
    d=pd.read_csv(p)
    start=time.monotonic()
    bad=0
    for j,b,q in grouped(d,size):
        if stop() or time.monotonic()-start>60*minutes:break
        if file(q).exists():continue
        if sum(f.stat().st_size for f in root.rglob('*.gz'))>315e6:return
        try:
            x=get(q,15000)
            print(j,len(b),x.object_id.nunique(),len(x),x.date.min(),x.date.max(),flush=True)
            if not set(x.object_id)<=set(b.object_id):raise ValueError('ID mismatch')
            bad=0
        except (requests.RequestException,ValueError) as e:
            print('lookup failure',type(e).__name__,str(e)[:460],flush=True)
            bad+=1
            if bad>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(67+bad*80)
if __name__=='__main__':live()
