"""Audit the other five-point paths, including very small perihelion solutions."""
import argparse,time,json
from season_identify import lookup,hits
from season_images import visits,outdir
from survey_api import ROOT
from season_flux import recover
import numpy as np,pandas as pd,requests


def targets():
    x=pd.read_csv(outdir/'audit.csv')
    x=x[(x.known_max>=1)&(x.peri<15)].copy()
    x['miss']=[json.loads((outdir/'support'/(k+'.json')).read_text())['max_miss'] for k in x.tag]
    return x.sort_values(['groups','miss'],ascending=[False,True])


def test(minutes,images):
    started=time.time()
    site=ROOT/'skybot'
    site.mkdir(exist_ok=True)
    check=set()
    out=[]
    for s in targets().itertuples():
        if (ROOT/'halt').exists() or (minutes and time.time()-started>60*minutes):break
        t=s.tag
        d=pd.read_csv(outdir/(t+'.csv'))
        if images:
            if s.groups<3 or s.miss>1.1:continue
            if hits(d,site):continue
            print('check',t,s.miss,flush=True)
            visits(t,3)
            path=outdir/(t+'-legacy.csv')
            if path.exists() and pd.read_csv(path).target.any():
                try:recover(t)
                except Exception as e:print('injections failed',str(e)[:90],flush=True)
            continue
        for r in d.sort_values(['flags','V']).itertuples():
            if hits(d,site):break
            if r.id in check or (site/(r.id+'.txt')).exists():continue
            if (ROOT/'halt').exists() or (minutes and time.time()-started>60*minutes):return
            check.add(r.id)
            try:lookup(r,site)
            except Exception as exc:
                print('unavailable',t,r.id,type(exc).__name__,flush=True)
                if isinstance(exc,requests.HTTPError) and exc.response.status_code in [401,403,429]:return
            time.sleep(14)
        matches=hits(d,site)
        out.append(dict(tag=t,miss=s.miss,fast=len(matches),checked=sum(
            (site/(key+'.txt')).exists() for key in d.id)))
        print(t,matches[:1],flush=True)
        pd.DataFrame(out).to_csv(outdir/'lowq.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--images',action='store_true')
    p.add_argument('--minutes',type=float,default=0)
    a=p.parse_args()
    test(a.minutes,a.images)
