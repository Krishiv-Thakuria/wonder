"""Plan DELVE samples using recent camera visits in the NOIRLab archive."""
from delve_visit import *
from astropy.time import Time
import requests,datetime as dt,json
from sky import vec,norm,AS,EQ2ECL,lonlat
from scipy.spatial import cKDTree
import io
root=dest/'recent'
def logs(k):
    a=dt.date(2019,7,1)+dt.timedelta(days=55*k)
    b=a+dt.timedelta(days=55)
    search=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],
            ['dateobs_center',str(a),str(b)],['exposure',23.,1400.]]
    fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','proposal','instrument']
    u=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/',params={'limit':18000},
             json={'outfields':fields,'search':search},timeout=(25,180))
    u.raise_for_status()
    t=u.json()
    if not isinstance(t,list) or len(t)>=18000:raise ValueError(str(t)[:100])
    a=pd.DataFrame(t[1:])
    if len(a):
        a=a.drop_duplicates('dateobs_center')
        a['band']=a.ifilter.str.split().str[0]
        a=a[a.band.isin(list('griz'))].dropna(subset=['ra_center','dec_center'])
    return a
def run():
    root.mkdir(exist_ok=True,parents=True)
    fail=0
    for k in range(15):
        if (ROOT/'halt').exists() or (root/'stop').exists():return
        path=root/f'{k:02d}.csv.gz'
        if path.exists() or path.with_suffix('.empty').exists():continue
        try:
            d=logs(k)
            if len(d):print('segment',k,len(d),d.dateobs_center.min(),d.dateobs_center.max(),flush=True)
            else:print('empty',k,flush=True)
            if len(d):d.to_csv(path,index=False)
            else:path.with_suffix('.empty').touch()
            fail=0
        except Exception as e:
            print(type(e).__name__,str(e)[:150],flush=True)
            fail+=1
            if fail>=2 or getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
        time.sleep(48+fail*48)
if __name__=='__main__':run()
