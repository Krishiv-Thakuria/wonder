"""Split near-date candidates into disjoint groups. Keep the seed numbers."""
from sky import DATA
from quick import measure
from verify_visits import run as verify
from concurrent.futures import ProcessPoolExecutor
import argparse,pandas as pd,numpy as np,time

def process(tag):
    start=time.monotonic()
    measure(tag,16.)
    print(tag,'initial fits finished in',round(time.monotonic()-start,2),flush=True)
    result=DATA/tag/'independent.csv'
    other=DATA/tag/'other.csv'
    for path in [result,other]:
        if path.exists():path.unlink()
    verify(tag,strict=True)
    print(tag,'verification finished in',round(time.monotonic()-start,2),flush=True)
    return tag

def aggregate(folder,parts):
    for name in ['rapid','independent','other']:
        table=[]
        for key in parts:
            path=DATA/key/(name+'.csv')
            if not path.exists() or path.stat().st_size<=1:continue
            table.append(pd.read_csv(path,dtype={'name':str,'code':str,'other':str}))
        if not table:continue
        df=pd.concat(table,ignore_index=True).sort_values('seed',kind='stable')
        if name!='other':assert df.seed.is_unique
        df.to_csv(folder/(name+'.csv'),index=False)
        if name=='rapid':
            t=df.query('joint<.3 and a>0 and r>28')
            print('fit totals',len(df),df.joint.count(),len(t),(t.held<.5).sum())
        if name=='independent':
            good=df.query('joint<.3 and a>0 and radius>28 and held<.5')
            print('strict totals',len(good),(good.max12h>2).sum(),(good.max90>2).sum(),
                  'remaining',len(good[good.max90<2]))
            print('solver differences',abs(df.held-df.quick_held).max(),abs(df.joint-df.quick_joint).max())

def run(tag,jobs):
    if not 1<=jobs<=8:raise ValueError('invalid job count')
    folder=DATA/tag
    d=pd.read_csv(folder/'near.csv')
    d.to_csv(folder/'cube.csv',index=False)
    ids=np.unique(d.seed)
    groups=np.array_split(ids,jobs)
    parts=[]
    for i,group in enumerate(groups):
        if not len(group):continue
        key=tag+'_part_'+str(i)
        path=DATA/key
        path.mkdir(exist_ok=True)
        # All parts need the identical lexical ordering of original batches.
        for p in [folder/'selected.csv',*folder.glob('batch*.csv')]:
            link=path/p.name
            if not link.exists():link.symlink_to(p.resolve())
        d[d.seed.isin(group)].to_csv(path/'cube.csv',index=False)
        parts.append(key)
    print('partitions',tag,len(d),len(ids),[len(g) for g in groups],flush=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        assert list(pool.map(process,parts))==parts
    aggregate(folder,parts)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['near_brief','near_pivot'])
    p.add_argument('--jobs',type=int,default=2)
    opt=p.parse_args()
    run(opt.tag,opt.jobs)
