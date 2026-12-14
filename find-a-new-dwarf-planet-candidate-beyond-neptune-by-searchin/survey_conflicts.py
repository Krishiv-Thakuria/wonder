"""Find shared observations and persistent sources in the reverse search."""
from pathlib import Path
import argparse,time
import numpy as np,pandas as pd
from sky import AS,lonlat,norm,vec
from survey_back import folder
from survey_api import ROOT,nsc,write
from survivor_refs import score


def shortlist():
    tables=[]
    for fn in sorted(folder.glob('*-audit.csv')):
        d=pd.read_csv(fn)
        if len(d):tables.append(d.assign(tag=fn.stem.removesuffix('-audit')))
    if not tables:return pd.DataFrame()
    x=pd.concat(tables,ignore_index=True)
    x=x[(x.hold<1)&(x.epochs==x.bound)&(x.q>15)&(x.H<6.5)].copy()
    x['key']=x.tag+'-'+x.seed.astype(str)
    x['prior']=x.old.str.split().map(lambda a:' '.join(sorted(a)))
    x['other_paths']=x.groupby('prior').key.transform('size')-1
    paths={}
    for r in x.itertuples():
        for obs in (r.old+' '+r.nsc).split():
            paths.setdefault(obs,set()).add(r.prior)
    x['shared']=[sum(len(paths[obs])>1 for obs in (r.old+' '+r.nsc).split()) for r in x.itertuples()]
    return x.sort_values(['best','hold','spread','key'])


def points(r):
    file=np.load(folder/(r.key+'.npz'))
    rows=np.r_[file['train'],file['extra']]
    for name in np.unique(rows['name']):
        q=rows[rows['name']==name]
        ra,dec=lonlat(vec(q['ra'],q['dec']).mean(axis=0))
        yield str(q['line'].min()),name.decode().strip(),ra,dec


def stationary(label,ra,dec):
    # Require a multi-year baseline for a positive stationary match.
    dest=folder/('persistent-'+label+'.csv.gz')
    if not dest.exists():
        sql=f"""select id,ra,dec,ndet,deltamjd,pmra,pmdec from nsc_dr2.object
          where q3c_radial_query(ra,dec,{ra:.8f},{dec:.8f},0.00083333)
          and ndet>=5 and deltamjd>=730"""
        raw=nsc(' '.join(sql.split()),timeout=90)
        if not raw.startswith(b'id,ra,dec'):raise ValueError('unexpected catalog')
        write(dest,raw)
        time.sleep(7)
    a=pd.read_csv(dest)
    if len(a)==0:return dict(distance=np.inf)
    dis=norm(vec(a.ra,a.dec)-vec(ra,dec))*AS
    j=dis.argmin()
    v=a.iloc[j]
    return dict(distance=dis[j],source=v.id,n=v.ndet,span=v.deltamjd)


def check(limit,minutes):
    end=time.monotonic()+minutes*60
    done=set()
    report=folder/'references.csv'
    out=pd.read_csv(report,dtype={'label':str}).to_dict('records') if report.exists() else []
    done.update(str(a['label']) for a in out)
    start=len(done)
    while True:
        x=shortlist()
        if len(x):
            x.to_csv(folder/'selected.csv',index=False)
            for r in x.itertuples():
                if r.spread>2.2 and r.best>1:continue
                for label,name,ra,dec in points(r):
                    if label in done:continue
                    if len(done)-start>=limit or (ROOT/'halt').exists() or (minutes and time.monotonic()>end):return
                    z=dict(key=r.key,label=label,name=name,ra=ra,dec=dec)
                    try:z.update(stationary(label,ra,dec))
                    except Exception as e:
                        print('unavailable',label,type(e).__name__,flush=True)
                        time.sleep(12)
                    if not z.get('distance',np.inf)<.6:
                        try:z['score']=score('reverse-'+label,[ra,dec]).get('score',np.nan)
                        except Exception as e:
                            print('image unavailable',label,type(e).__name__,flush=True)
                            time.sleep(12)
                    out.append(z)
                    done.add(label)
                    pd.DataFrame(out).to_csv(report,index=False)
                    print(r.key,name,'distance',z.get('distance'),'score',z.get('score'),flush=True)
        if not minutes or time.monotonic()>end or (ROOT/'halt').exists():return
        time.sleep(45)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=42)
    p.add_argument('--minutes',type=float,default=0)
    args=p.parse_args()
    check(args.limit,args.minutes)
