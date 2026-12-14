"""Held seasons, independent reference images and PS1 paths for single-position links."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import pandas as pd
from sky import DATA
from survivors import candidates,source
from season_veto import cases,check,report
from near_sources import run as background
from survivor_ps1 import run as stack

def run(tags,stage):
    for tag in tags:
        if not (DATA/tag/'independent.csv').exists():
            print(tag,'no shortlist file')
            continue
        ii=candidates(tag)
        if not len(ii):
            print(tag,'no surviving fits')
            continue
        print(tag,'survived',len(ii),flush=True)
        if stage in ['all','season']:
            items=list(cases(tag))
            out=[]
            with ProcessPoolExecutor(max_workers=2) as pool:
                for j,part in enumerate(pool.map(check,items)):
                    out.extend(part)
                    if j%10==0:print(tag,j,flush=True)
            report(tag,pd.DataFrame(out))
        if stage in ['all','references']:
            background(tag,500)
        if stage in ['all','stack'] and tag=='lone_short':
            stack([(tag,int(i)) for i in sorted(ii)],limit=60)
        source.cache_clear()

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='+')
    p.add_argument('--stage',choices=['all','season','references','stack'],default='all')
    a=p.parse_args()
    run(a.tags,a.stage)
