import json, pathlib, urllib.parse, urllib.request
from pathlib import Path
cache=Path('data');cache.mkdir(exist_ok=True)
def get(url,params,path):
    path=cache/path
    if not path.exists():
        with urllib.request.urlopen(url+'?'+urllib.parse.urlencode(params),timeout=60) as r:
            b=r.read()
        path.write_bytes(b)
    return path.read_bytes()
def screen():
    js=json.loads(get('https://ssd-api.jpl.nasa.gov/sbdb_query.api',{'fields':'pdes,first_obs,last_obs,data_arc,n_obs_used,condition_code,H,a,e,i,epoch,om,w,ma','sb-kind':'a','sb-cdata':json.dumps({'AND':['first_obs|GT|2018-04-01','last_obs|LT|2024-01-01','data_arc|LT|45','data_arc|GT|2','condition_code|GE|6','H|LT|20']},separators=(',',':')),'sort':'H','full-prec':'true'},'full.json'))
    return [dict(zip(js['fields'],row)) for row in js['data']]
if __name__=='__main__':
    d=screen(); print(len(d));print(*d[:5],sep='\n')

import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.utils import iers
iers.conf.auto_download=False

def rank(rows):
    # Cheap heliocentric two-body prefilter only. Use Horizons for pointing.
    def col(k):return np.array([float(row[k]) for row in rows])
    a,e=col('a'),col('e'); i,node,peri,ma=np.deg2rad([col(k) for k in ['i','om','w','ma']]); t=Time([r['last_obs'] for r in rows]); jd,ix=np.unique(t.jd,return_inverse=True); jd=Time(jd,format='jd')
    earth=(get_body_barycentric('earth',jd)-get_body_barycentric('sun',jd)).xyz.value[:,ix]
    M=ma+0.01720209895*(t.jd-col('epoch'))/a**1.5
    E=M.copy()
    for _ in range(16):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=peri+np.arctan2((1-e*e)**.5*np.sin(E),np.cos(E)-e);r=a*(1-e*np.cos(E))
    x=r*(np.cos(node)*np.cos(f)-np.sin(node)*np.sin(f)*np.cos(i)); y=r*(np.sin(node)*np.cos(f)+np.cos(node)*np.sin(f)*np.cos(i)); z=r*np.sin(f)*np.sin(i)
    ob=np.deg2rad(23.43928); d=np.array([x,y*np.cos(ob)-z*np.sin(ob),z*np.cos(ob)+y*np.sin(ob)])-earth
    dist=np.linalg.norm(d,axis=0);ra=np.rad2deg(np.arctan2(d[1],d[0]))%360;dec=np.rad2deg(np.arcsin(d[2]/dist))
    phase=np.arccos(np.clip(np.sum((d+earth)*d,axis=0)/(r*dist),-1,1)); u=np.tan(phase/2); mag=col('H')+5*np.log10(r*dist)-2.5*np.log10(.85*np.exp(-3.33*u**.63)+.15*np.exp(-1.87*u**1.22))
    idx=np.argsort(mag)
    return [dict(rows[j],V=round(float(mag[j]),2),ra=round(float(ra[j]),4),dec=round(float(dec[j]),4),delta=round(float(dist[j]),3)) for j in idx if dec[j]>-22 and dist[j]>.20 and mag[j]<21.3]
