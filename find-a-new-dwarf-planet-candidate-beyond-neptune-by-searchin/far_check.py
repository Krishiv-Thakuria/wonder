"""Test the distant shortlist for stationary light and archival recovery."""
from survivors import candidate,candidates
from survivor_refs import score
from fink_tests import images
from sky import vec,norm,lonlat,AS,DATA
from season_veto import cases
import argparse,json,time
import numpy as np,pandas as pd

def run(tag,mode,wanted=None):
    unique=set()
    for name,seed,a,t,st in cases(tag):
        if wanted is not None and seed!=wanted:continue
        ids=tuple(sorted(a['line'].tolist()))
        if ids in unique:continue
        unique.add(ids)
        print('testing',seed,ids,flush=True)
        f,raw,start=candidate(tag,seed)
        p=DATA/tag/('test-'+str(seed))
        p.mkdir(exist_ok=True)
        if mode=='holdout':
            from fink_holdout import follow
            follow(f,raw,p,2.475)
        elif mode=='stack':
            try:images(f,p,60)
            except Exception as e:print('error',repr(e)[:120],flush=True)
        else:
            out=[]
            for label in np.unique(a['name']):
                b=a[a['name']==label]
                u=vec(b['ra'],b['dec'])
                rd=lonlat(u.mean(axis=0))
                info=dict(label=label.decode().strip(),station=b['code'][0].decode(),
                   ra=rd[0],dec=rd[1],motion=norm(u[0]-u[-1])*AS)
                try:info.update(score('far-light-'+str(b['line'][0]),rd))
                except Exception as e:print('missing',type(e).__name__,flush=True)
                out.append(info)
                print(info,flush=True)
                pd.DataFrame(out).to_csv(p/'refs.csv',index=False)
                time.sleep(3)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--mode',choices=['stack','refs','holdout'],default='refs')
    p.add_argument('--tag',default='far')
    p.add_argument('--seed',type=int)
    opt=p.parse_args()
    run(opt.tag,opt.mode,opt.seed)
