"""Check all two-short-visit seeds for fourth epochs via a cube index."""
from sky import DATA,rows,daily_earth,vec
from fourth import load_seeds
import pandas as pd,numpy as np
import time,subprocess,argparse

def catalog():
    p=DATA/'cube.bin'
    if p.exists():return p
    obs=rows()
    earth=daily_earth()
    grid=np.arange(48006.,61500.,12.)
    with p.with_suffix('.tmp').open('wb') as fp:
        np.array([len(obs)],dtype='u8').tofile(fp)
        earth(grid+.0008).tofile(fp)
        for k in range(0,len(obs),200000):
            a=obs[k:k+200000]
            u=vec(a['ra'],a['dec'])
            np.column_stack([u,earth(a['mjd']+.0008),a['mjd']]).tofile(fp)
    p.with_suffix('.tmp').replace(p)
    return p

def build(tag):
    f=DATA/tag
    s=pd.read_csv(f/'selected.csv',dtype={'name':str,'code':str},keep_default_na=False)
    b=f/'seeds.bin'
    with b.open('wb') as fp:
        for file in sorted(f.glob('batch*.csv')):
            d=pd.read_csv(file)
            if not len(d):continue
            t=s.mjd.values[d[['i','j','k']].values]
            state=d[['x','y','z','vx','vy','vz','epoch']].values
            np.column_stack([state,t]).astype('f8').tofile(fp)
    return b

def run(tag,limit=5.):
    f=DATA/tag
    binary=(DATA/('all_fourth_'+tag)).resolve()
    subprocess.run(['c++','-std=c++17','-O3','all_fourth.cpp','-o',binary],check=True)
    inp=catalog()
    seeds=build(tag)
    out=f/'cube.csv'
    start=time.monotonic()
    print('checking',seeds.stat().st_size//80,flush=True)
    subprocess.run([binary,inp,seeds,out.with_suffix('.temp'),str(limit)],check=True)
    out.with_suffix('.temp').replace(out)
    d=pd.read_csv(out)
    print('seconds',time.monotonic()-start,'rows',len(d),'seeds',d.seed.nunique(),'within 1',d[d.sep<1].seed.nunique(),flush=True)
    old=f/'extra.csv'
    if old.exists():
        prev=pd.read_csv(old).query('gap>140')
        join=prev.merge(d,on=['seed','row'],how='outer',indicator=True)
        print('comparison',join._merge.value_counts(),flush=True)
        print('max discrepancy',abs(join.sep_x-join.sep_y).max(),flush=True)
        if (join._merge!='both').any():print(join[join._merge!='both'].head())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['pivot','sparse','wide','brief'])
    run(p.parse_args().tag)
