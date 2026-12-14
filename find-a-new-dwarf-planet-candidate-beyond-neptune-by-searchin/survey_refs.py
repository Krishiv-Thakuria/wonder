"""Independent Legacy Surveys reference-image check for NSC quartets."""
from survivor_refs import score
from survey_api import ROOT
import time
import pandas as pd
import numpy as np


def load(tile,seed=0,sub='pairs'):
    p=ROOT/sub
    q=pd.read_csv(p/f'{tile:04d}.csv.gz').iloc[seed]
    d=pd.read_csv(p/f'{tile:04d}.sources.csv.bz2')
    return d.iloc[q[['i','j','k','l']].to_numpy().astype(int)].copy(), q


def stamps(tile,seed=0,sub='pairs'):
    x,q=load(tile,seed,sub)
    out=[]
    path=ROOT/'reference'
    path.mkdir(exist_ok=True)
    for r in x.itertuples():
        tag='nsc-'+str(r.id)
        try:
            v=score(tag,(r.ra,r.dec))
            out.append(dict(id=r.id,mjd=r.mjd,ra=r.ra,dec=r.dec,**v))
            print(tile,seed,r.id,'score',round(v.get('score',np.nan),3),flush=True)
        except Exception as e:
            print(tile,seed,r.id,'unavailable',str(e)[:140],flush=True)
            time.sleep(6)
    if out:pd.DataFrame(out).to_csv(path/f'{sub}-{tile}-{seed}.csv',index=False)
    return out

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('seed',type=int,nargs='?',default=0)
    p.add_argument('--sub',default='pairs')
    args=p.parse_args()
    stamps(args.tile,args.seed,args.sub)
