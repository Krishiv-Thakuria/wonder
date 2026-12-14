"""Measure repeated objects within three arcseconds of each of the five detections."""
from galactic_case import folder,model
from survey_api import nsc,write
from sky import vec,norm,AS
import time,pandas as pd,numpy as np

def run():
    folder.mkdir(exist_ok=True,parents=True)
    d,f=model(True)
    p=folder/'plane70-stars.csv.gz'
    if not p.exists():
        queries=[]
        for r in d.itertuples():
            queries.append(f"q3c_radial_query(ra,dec,{r.ra:.8f},{r.dec:.8f},0.00083333)")
        sql='select id,ra,dec,ndet,deltamjd,pmra,pmdec,gmag,rmag,imag from nsc_dr2.object where ndet>=3 and deltamjd>365 and ('+' or '.join(queries)+')'
        data=nsc(sql,timeout=120)
        if not data.startswith(b'id,ra,dec,'):raise ValueError('missing table')
        write(p,data)
    a=pd.read_csv(p)
    w=[]
    for r in d.itertuples():
        delta=AS*norm(vec(a.ra,a.dec)-vec(r.ra,r.dec))
        z=a[delta<3].copy()
        z['offset']=delta[delta<3]
        z['anchor']=r.id
        print(r.id,'persistent objects',len(z), 'closest',min(delta,default=np.inf))
        w.append(z)
    if w:pd.concat(w).to_csv(folder/'plane70-nearby.csv',index=False)

if __name__=='__main__':run()
