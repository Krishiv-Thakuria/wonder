"""Recover measurements merged into short groups outside a prior published arc."""
from survey_repeat import prior_orbit
from survey_fields import exposures
from survey_extend import solution, Catalog
from survey_api import ROOT,nsc,write
from survey_control import alltruth
from sky import vec,AS,norm
import numpy as np,pandas as pd
import argparse,time,re

folder=ROOT/'merged'


def recover(name,tag):
    d=alltruth()
    fit=prior_orbit(name)
    d=d[(d.name==name)&(d.match)].copy().sort_values('mid')
    if not len(d):return
    e=exposures().sort_values('mjd')
    # Restrict the detailed check to the B1 observing campaign.
    x=e[e.mjd.between(58723,58756)&(e['filter']=='VR')].copy()
    x['mid']=x.mjd+x.exptime/172800.
    rd,_,_=fit.predict(x.mid.values,'W84')
    x['a'],x['b']=rd.T
    x=x[AS*norm(vec(*rd.T)-vec(x.ra,x.dec))<1.10*3600]
    sets=[]
    for day,g in x.groupby(x.mid.astype(int)):
        a,b=g.a.mean(),g.b.mean()
        radius=(max(norm(vec(g.a,g.b)-vec(a,b))*AS)+26)/3600
        p=folder/(tag+'-'+str(day)+'.csv.gz')
        if not p.exists():
            sql=f"""select id,mjd,ra,dec,deltamjd,ndet,vrmag,flags from nsc_dr2.object
            where q3c_radial_query(ra,dec,{a:.7f},{b:.7f},{radius:.7f})
            and mjd between {day} and {day+1} and deltamjd<0.4"""
            data=nsc(' '.join(sql.split()))
            if not data.startswith(b'id,mjd,ra,dec'):raise ValueError('bad table')
            write(p,data)
            time.sleep(15)
        t=pd.read_csv(p)
        if not len(t):continue
        pred=fit.predict(t.mjd.values+60/86400,'W84')[0]
        t['sep']=AS*norm(vec(*pred.T)-vec(t.ra,t.dec))
        sets.append(t[t.sep<.75].copy())
        print(day,len(g),'nearby groups',sum(t.sep<.75),flush=True)
    if not sets:return
    s=pd.concat(sets)
    print('groups',len(s),'measurements',s.ndet.sum(),flush=True)
    if not len(s):return
    assert all(re.fullmatch(r'\d+_\d+',z) for z in s.id)
    where=','.join("'"+z+"'" for z in s.id)
    path=folder/(tag+'-members.csv.gz')
    if not path.exists():
        sql=f"""select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,fwhm,flags,measid,
                objectid,exposure,filter from nsc_dr2.meas where objectid in ({where})"""
        data=nsc(' '.join(sql.split()),timeout=350)
        if not data.startswith(b'mjd,ra,dec'):raise ValueError('bad table')
        write(path,data)
    m=pd.read_csv(path)
    w=m.merge(x[['exposure','mid','expnum']],on='exposure',validate='many_to_one')
    w=w.rename(columns={'mag_auto':'mag','magerr_auto':'err'})
    pred=fit.predict(w.mid.values,'W84')[0]
    w['sep']=norm(vec(*pred.T)-vec(w.ra,w.dec))*AS
    w['solo']=w.objectid.isin(d.id)
    w=w.sort_values('mid')
    w.to_csv(folder/(tag+'-all.csv'),index=False)
    print(w.groupby(w.mid.astype(int)).agg({'sep':['size','median','max'],'solo':'sum'}).round(3),flush=True)
    keep=w[(w.sep<.60)&(w['flags']<=3)&(w.err<.27)&w.fwhm.between(.55,2.5)]
    keep=keep.drop_duplicates('expnum').reset_index(drop=True)
    print('new selection',len(keep),flush=True)
    if len(keep):
        import survey_extend
        survey_extend.dest=folder
        rec=solution(Catalog(),name,keep)
        print({k:round(float(v),4) if k!='name' else v for k,v in rec.items()},flush=True)
        pd.DataFrame([rec]).to_csv(folder/(tag+'-result.csv'),index=False)


if __name__=='__main__':
    folder.mkdir(exist_ok=True,parents=True)
    p=argparse.ArgumentParser()
    p.add_argument('--name',default='2025 TW77')
    name=p.parse_args().name
    assert re.fullmatch('[0-9A-Za-z ]+',name)
    recover(name,name.replace(' ','_'))
