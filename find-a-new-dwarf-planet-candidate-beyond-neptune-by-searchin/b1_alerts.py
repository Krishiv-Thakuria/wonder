"""Public single detections around the extrapolated 2026 B1 orbit family."""
from fink_archive import fetch,path
from fink_search import read
import pandas as pd, numpy as np, time
import requests
from survey_api import ROOT

# Cover the June-December motion and vary the distance between 39 and 47 au.
centers=[(358.2,.7),(359.9,1.4),(356.5,.03),(1.6,2.1),
         (354.8,-.65),(3.3,2.79),(353.1,-1.32),(5.,3.46),(351.4,-2.)]


def alerts():
    data=[]
    for a,b in centers:
        p=path(a,b)
        if not p.exists():continue
        q=read(p)
        if len(q):data.append(q)
    if not data:return pd.DataFrame()
    q=pd.concat(data,ignore_index=True).drop_duplicates('diaSourceId')
    q['id']=q.diaSourceId.astype(str)
    q['station']='X05'
    return q


if __name__=='__main__':
    failures=0
    for a,b in centers:
        if path(a,b).exists():continue
        if (ROOT/'halt').exists():break
        try:
            fetch(a,b)
            failures=0
        except Exception as e:
            print(repr(e)[:120],flush=True)
            failures+=1
            if failures>=3 or (isinstance(e,requests.HTTPError) and e.response.status_code in (403,429)):break
        time.sleep(35)
    q=alerts()
    if len(q):print('singletons',len(q),'epochs',q.mjd.nunique(),'range',q.mjd.min(),q.mjd.max())
