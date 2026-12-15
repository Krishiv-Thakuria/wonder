"""Retrieve individual Sloan drift-scan detections and exposure times."""
from survey_api import ROOT,write
from pathlib import Path
import numpy as np,pandas as pd,requests,hashlib,time

folder=ROOT/'stripe'
service='https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch'


def query(sql):
    sql=' '.join(sql.split())
    path=folder/(hashlib.sha256(sql.encode()).hexdigest()[:20]+'.csv.gz')
    if not path.exists():
        if (folder/'stop').exists():raise RuntimeError('SkyServer queries paused')
        r=requests.get(service,params={'cmd':sql,'format':'csv'},timeout=(25,135))
        if r.status_code!=200:print(r.text[:300],flush=True)
        r.raise_for_status()
        if not r.content.startswith(b'#Table1'):raise ValueError(r.text[:150])
        raw=r.content.split(b'\n',1)[1]
        if b'Error' in raw or not raw.endswith(b'\n'):raise ValueError(raw[-120:])
        write(path,raw)
        print('rows',raw.count(b'\n')-1,flush=True)
    return pd.read_csv(path)


def fields(ra,dec,radius):
    return query(f'''select top 2500 f.fieldID,f.run,f.rerun,f.camcol,f.field,f.ra,f.dec,
    f.mjd_r,f.tai_r,f.quality from Field f where f.ra between {ra-radius} and {ra+radius}
    and f.dec between {dec-radius} and {dec+radius}''')


def points(ra,dec,radius):
    return query(f'''select top 50000 p.objID,p.run,p.rerun,p.camcol,p.field,p.ra,p.dec,p.type,p.mode,
     p.psfMag_g,p.psfMag_r,p.psfMag_i,p.psfMagErr_r,p.rowv,p.colv,p.flags,p.fieldID
     from dbo.fGetNearbyObjAllEq({ra},{dec},{radius}) n join PhotoObjAll p on n.objID=p.objID where p.psfMag_r between 14 and 25''')


if __name__=='__main__':
    for fn,args in [(fields,(37.67305,-.73801,.18)),(points,(37.67305,-.73801,.13))]:
        try:
            d=fn(*args)
            print(d.shape,d.run.nunique(),flush=True)
            print(d.head(3).to_string(index=False),flush=True)
        except requests.RequestException as e:
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        time.sleep(12)
