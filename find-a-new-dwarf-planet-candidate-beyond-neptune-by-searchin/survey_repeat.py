"""Retrieve all NSC measurements along a path, including merged objects."""
import time, argparse, hashlib
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from survey_extend import archive,solve,Catalog,state,ROOT,alltruth
from survey_api import nsc,write
from survey_fields import exposures
from sky import vec,lonlat,basis,norm,AS

folder=ROOT/'repeat'


def fetch(ra,dec,rad,lower,upper):
    sql=f"""select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,flags,asemi,bsemi,fwhm,
    class_star,ccdnum,measid,objectid,exposure,filter
    from nsc_dr2.meas where q3c_radial_query(ra,dec,{ra:.7f},{dec:.7f},{rad:.7f})
    and mjd between {lower:.8f} and {upper:.8f}"""
    sql=' '.join(sql.split())
    path=folder/(hashlib.sha256(sql.encode()).hexdigest()[:20]+'.csv.gz')
    if not path.exists():
        start=time.time()
        data=nsc(sql,timeout=350)
        if not data.startswith(b'mjd,ra,dec,') or not data.endswith(b'\n') or b'ERROR' in data:
            raise ValueError('table returned incomplete')
        print('radius',rad,'rows',data.count(b'\n')-1,'sec',round(time.time()-start,1),flush=True)
        write(path,data)
        time.sleep(10)
    return pd.read_csv(path)


def prior_orbit(name):
    a=archive(name)
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    return solve(a,state(cat,j),cat.t[j])


def around(name,visits,fit):
    visits=visits.sort_values('mid').drop_duplicates('expnum').copy()
    xy=fit.predict(visits.mid.values,'W84')[0]
    uv=vec(*xy.T)
    c=uv.mean(0)
    c/=norm(c)
    center=lonlat(c)
    rad=round((max(AS*norm(uv-c))+69)/3600,6)
    print(name,len(visits),'visits',np.round(center,5),rad,flush=True)
    assert rad<.16
    w=fetch(*center,rad,visits.mid.min()-.01,visits.mid.max()+.01)
    w=w.merge(visits[['exposure','expnum','mid','depth','seeing']],on='exposure',validate='many_to_one')
    if len(w)==0:return w
    w['group']=w.groupby('objectid').measid.transform('size')
    v=vec(*fit.predict(w.mid.values,'W84')[0].T)
    z=(vec(w.ra,w.dec)-v)
    w['east'],w['north']=(AS*np.einsum('nij,nj->ni',basis(v)[:,:2],z)).T
    w['sep']=AS*norm(z)
    return w.sort_values('mid')


def run(name):
    fit=prior_orbit(name)
    d=alltruth()
    old=archive(name)
    d=d[(d.name==name)&((d.mid<old['mjd'].min()-90)|(d.mid>old['mjd'].max()+90))].copy()
    meta=exposures().rename(columns={'fwhm':'seeing'})
    d=d.merge(meta[['expnum','exposure','seeing']],on='expnum',validate='many_to_one')
    d=d.sort_values('mid')
    if not len(d):return
    chunks=np.cumsum(d.mid.diff().fillna(0)>3.)
    for i,g in d.groupby(chunks):
        w=around(name,g,fit)
        if len(w):
            label=name.replace(' ','_')+str(i)
            w.to_csv(folder/(label+'.csv.gz'),index=False)
            q=w[w.sep<.65]
            print('total',len(w),'near',len(q),'groups',q.objectid.nunique(),flush=True)
            print(q[['mjd','expnum','mag_auto','magerr_auto','fwhm','seeing','flags','objectid','group','sep']].round(3).to_string(index=False)[:2400],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',nargs='+')
    names=p.parse_args().name
    folder.mkdir(exist_ok=True,parents=True)
    for name in names:
        try:run(name)
        except Exception as e:print(name,repr(e)[:200],flush=True)
