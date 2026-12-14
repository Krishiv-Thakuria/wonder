"""Look for competing fast motion and catalog matches for an apparent quartet."""
from survey_refs import load,ROOT
from survey_fields import exposures
from sky import norm,AS,vec
from pixels import project
import argparse,time,requests
import numpy as np,pandas as pd


def neighbors(tile,seed=0,sub='pairs'):
    d,_=load(tile,seed,sub)
    raw=pd.read_csv(ROOT/'fields'/f'{tile:04d}.csv.gz')
    exp=exposures()
    for r in d.itertuples():
        a=raw[(abs(raw.mjd-r.start)<.4)&(raw.mjd!=r.start)].copy()
        if not len(a):continue
        xy=project(a[['ra','dec']].values,[r.ra,r.dec])
        a['dx'],a['dy']=xy.T
        a['hours']=24*(a.mjd-r.start)
        a['rate']=norm(xy)/abs(a.hours)
        for row in a[(a.rate<100)&(abs(a.mag-r.mag)<1.6)].itertuples():
            close=exp[abs(exp.mjd-row.mjd)<.000005]
            if not len(close):continue
            visit=close.iloc[0]
            elapsed=(row.mjd+visit.exptime/172800.-r.mjd)*24
            print(r.id,row.id,'hours',round(elapsed,5),'filter',r.filter,visit['filter'],
                  'mag',round(r.mag,3),round(row.mag,3),'east/north arcsec per hour',
                  round(row.dx/elapsed,2),round(row.dy/elapsed,2),'offset',
                  round(np.hypot(row.dx,row.dy),3),'exposures',r.expnum,visit.expnum,flush=True)


def skybot(tile,seed=0,sub='pairs'):
    d,_=load(tile,seed,sub)
    folder=ROOT/'skybot'
    folder.mkdir(exist_ok=True)
    for row in d.itertuples():
        file=folder/(row.id+'.txt')
        if not file.exists() or not file.stat().st_size:
            try:
                q={'-ep':round(row.mjd+2400000.5,8),'-ra':row.ra,'-dec':row.dec,
                   '-rs':30,'-mime':'text','-output':'basic','-observer':'W84','-filter':0}
                r=requests.get('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',
                               params=q,timeout=90)
                r.raise_for_status()
                if not r.text.strip():
                    # Distinguish an empty response from a documented zero.
                    time.sleep(10)
                    q['-rs']=90
                    r=requests.get('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',
                                   params=q,timeout=90)
                    r.raise_for_status()
                if not r.text.lstrip().startswith('# Flag'):raise ValueError('no valid flag in response')
                file.write_bytes(r.content)
            except Exception as e:
                print('failed',row.id,str(e)[:120],flush=True)
                if isinstance(e,requests.HTTPError) and e.response.status_code in [401,403,429]:break
            time.sleep(8)
        if file.exists():print(row.id,file.read_text()[:600],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('seed',type=int,nargs='?',default=0)
    p.add_argument('--sub',default='pairs')
    p.add_argument('--skybot',action='store_true')
    a=p.parse_args()
    neighbors(a.tile,a.seed,a.sub)
    if a.skybot:skybot(a.tile,a.seed,a.sub)
