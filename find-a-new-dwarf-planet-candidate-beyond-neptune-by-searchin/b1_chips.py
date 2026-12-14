"""Predefined independent follow-up exposures when viewer cutouts fail."""
import argparse,time,re
import pandas as pd
from decam import retrieve
from b1_archive import folder
from survey_api import ROOT
from pathlib import Path


def run(minutes=90,count=4):
    start=time.time()
    path=folder/'chips'
    path.mkdir(exist_ok=True)
    d=pd.read_csv(folder/'archive.csv')
    for stamp in ['180907_042122','180912_025508','170917_033958','170920_023421'][:count]:
        if (ROOT/'halt').exists() or time.time()-start>minutes*60:break
        for row in d[d.id.str.contains(stamp)].itertuples():
            if not re.fullmatch(r'c4d_[A-Za-z0-9_]+\.fits\.fz',row.id):raise ValueError(row.id)
            if not re.fullmatch('[0-9a-f]{32}',row.md5sum):raise ValueError('bad archive key')
            if sum(f.stat().st_size for f in path.iterdir())>1200000000:break
            print('request',row.id,round(row.sigma,3),flush=True)
            try:retrieve(row,timeout=240,folder=path)
            except Exception as e:print('unavailable',repr(e)[:140],flush=True)
            time.sleep(20)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=90)
    p.add_argument('--count',type=int,choices=(1,2,3,4),default=4)
    args=p.parse_args()
    run(args.minutes,args.count)
