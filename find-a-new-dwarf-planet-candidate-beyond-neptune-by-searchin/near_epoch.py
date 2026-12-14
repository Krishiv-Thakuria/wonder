"""Search the entire two- and three-short-visit sets at 0.55 to 140 days."""
from all_fourth import catalog,build
from quick import measure
from verify_visits import run as verify
from sky import DATA
import numpy as np,pandas as pd
import argparse,time,subprocess,shutil

def check_against_tree(d):
    path=DATA/'wide'
    if not (path/'extra.csv').exists():return
    other=pd.read_csv(path/'extra.csv').query('gap<=140').copy()
    idx=pd.read_csv(path/'batch0.csv',usecols=['seed']).seed.to_numpy()
    other['seed']=idx[other.seed]
    same=d[d.seed.isin(idx)].merge(other,on=['seed','row'],how='outer',indicator=True)
    print('near tree comparison',same._merge.value_counts().to_dict(),
          'max difference',abs(same.sep_x-same.sep_y).max(),flush=True)

def scan(tag,jobs=1,start=0):
    binary=(DATA/('near_epochs_'+tag)).resolve()
    subprocess.run(['c++','-std=c++17','-O3','all_fourth.cpp','-o',binary],check=True)
    base=DATA/tag
    folder=DATA/('near_'+tag)
    folder.mkdir(exist_ok=True)
    for p in [base/'selected.csv',*base.glob('batch*.csv')]:
        link=folder/p.name
        if not link.exists():link.symlink_to(p.resolve())
    inp=catalog()
    seeds=base/'seeds.bin'
    if not seeds.exists():seeds=build(tag)
    out=folder/'near.csv'
    before=time.monotonic()
    tmp=out.with_suffix('.temp')
    prefix=out.with_suffix('.prefix')
    if start:
        # Resume only after a completed, explicitly recorded prefix.
        old=pd.read_csv(prefix)
        if not (old.seed<start).all():raise ValueError('overlapping prefix')
    subprocess.run([binary,inp,seeds,tmp,'5','near',str(jobs),str(start)],check=True)
    with tmp.open('wb') as dst:
        if start:
            with prefix.open('rb') as src:shutil.copyfileobj(src,dst)
        else:dst.write(b'seed,row,gap,sep\n')
        for j in range(jobs):
            part=tmp.with_name(tmp.name+'.'+str(j))
            with part.open('rb') as src:shutil.copyfileobj(src,dst)
            part.unlink()
    tmp.replace(out)
    d=pd.read_csv(out)
    print('search',tag,round(time.monotonic()-before,2),'rows',len(d),'seeds',d.seed.nunique(),
          'within 1',d[d.sep<1].seed.nunique(),flush=True)
    if tag=='pivot':check_against_tree(d)
    return d

def process(tag,limit):
    folder=DATA/('near_'+tag)
    d=pd.read_csv(folder/'near.csv')
    # Keep all positions around each selected orbit, including wider misses.
    d=d[d.groupby('seed').sep.transform('min')<=limit]
    d.to_csv(folder/'cube.csv',index=False)
    print('processing',tag,'min separation <=',limit,'seeds',d.seed.nunique(),flush=True)
    measure('near_'+tag,16.)
    verify('near_'+tag,strict=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['pivot','brief'])
    p.add_argument('--stage',choices=['scan','fit','both'],default='both')
    p.add_argument('--limit',type=float,default=5.)
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--start',type=int,default=0)
    args=p.parse_args()
    if args.stage!='fit':scan(args.tag,args.jobs,args.start)
    if args.stage!='scan':process(args.tag,args.limit)
