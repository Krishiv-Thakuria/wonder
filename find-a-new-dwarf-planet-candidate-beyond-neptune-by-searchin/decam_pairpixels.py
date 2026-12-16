"""Check whether sources recur on images well away from the original dates."""
from decam_angulargraph import points,work,all_visits,ROOT
import hsc_static as hs
import legacy
import numpy as np,pandas as pd
import time,requests

def anchors(w,ex):
    z=points(w,ex)
    d=pd.read_csv(w/'checks.csv')
    ids=pd.unique(d[['first','second']].to_numpy().ravel())
    return z[z.objectid.isin(ids)].groupby('objectid').agg({'ra':'mean','dec':'mean','mjd':'mean'}).rename_axis('name').loc[ids].reset_index()

def expose(p,r,size=86):
    f=p/(r.name+'.tgz')
    if not f.exists():
        url='https://www.legacysurvey.org/viewer/exposures-tgz/'
        params={'ra':round(r.ra,6),'dec':round(r.dec,6),'size':size,'layer':'ls-dr10'}
        with requests.get(url,params=params,timeout=(30,204),stream=True) as reply:
            reply.raise_for_status()
            raw=bytearray()
            for v in reply.iter_content(65536):
                raw.extend(v)
                if len(raw)>25000000:raise ValueError('large archive')
        if raw[:2]!=b'\x1f\x8b':raise ValueError(raw[:65])
        f.write_bytes(raw)
    rows=[]
    for fr in legacy.frames(f):
        d=legacy.score(fr,[r.ra,r.dec])
        if d is None:continue
        rows.append(dict(name=r.name,dt=d['mjd']-r.mjd,**d))
    if not rows:return
    d=pd.DataFrame(rows).sort_values('mjd')
    d.to_csv(p/(r.name+'.csv'),index=False)
    q=d[abs(d.dt)>2.].drop_duplicates('exp')
    print(r.name,len(d),'other',len(q),'S/N>3',sum(q.sn>3),'S/N>5',sum(q.sn>5),flush=True)
    print(q.nlargest(5,'sn')[['exp','dt','band','sn','mag','n','exceed']].round(3).to_string(index=False),flush=True)

def check(i=1053,take=4,coadds=False):
    w=work/str(i)
    p=w/'pair-anchors'
    p.mkdir(exist_ok=True)
    hs.area=p
    x=anchors(w,all_visits())
    if i==1053:
        order=['155143_13188','154120_15332','154630_16172','154119_15285']
        x=x.set_index('name').loc[order+[z for z in x.name if z not in order]].reset_index()
    failed=0
    for r in x.head(take).itertuples():
        if (ROOT/'halt').exists() or (w/'stop').exists():break
        if sum(a.stat().st_size for a in p.glob('*.tgz'))>85000000:break
        try:
            if coadds:
                h,a=hs.retrieve(r)
                print(hs.measure(h,a,r))
            else:expose(p,r)
            failed=0
        except (requests.RequestException,ValueError) as e:
            failed+=1
            print(str(e)[:78],flush=True)
            if failed>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        time.sleep(66)
if __name__=='__main__':check()
