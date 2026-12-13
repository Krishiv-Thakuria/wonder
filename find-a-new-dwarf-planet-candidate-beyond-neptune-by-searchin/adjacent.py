"""Find a new two-night arc and link it to a different opposition.
Require at least one extra season, distinct from all three seed nights.
"""
from sky import DATA,rows,norm,vec,AS,stations
from triples import select,Link
from fourth import index,find,load_seeds
from tracks import load
from contextlib import redirect_stdout
from pathlib import Path
import pandas as pd,numpy as np,time,argparse
def search(df,seed,trial):
    # Displace each single-night tracklet independently for the controls.
    link=Link(df,shuffle=seed,maglim=7.3,gate=3.5)
    df.to_csv(trial/'selected.csv',index=False)
    names=df.name.values
    buf=[]
    for j in range(len(df)):
        for q in link.search(j,adjacent=True):
            i,k=q['i'],q['k']
            if names[i]==names[j] or names[k]==names[j]:continue
            buf.append(q)
        if j%1000==0:print(j,len(buf),link.counts.tolist(),flush=True)
    print('end',len(buf),link.counts.tolist(),flush=True)
    pd.DataFrame(buf).to_csv(trial/'batch0.csv',index=False)

def run(n):
    frames,ix=load()
    df=select(frames,.5)
    obs=rows()
    ids,tree=index(obs)
    results=[]
    for i in range(n+1):
        start=time.monotonic()
        tag='adj%03d'%i
        trial=DATA/tag
        trial.mkdir(exist_ok=True)
        with (trial/'log.txt').open('a') as fp,redirect_stdout(fp):
            if not (trial/'batch0.csv').exists():search(df,i,trial)
            if not (trial/'extra.csv').exists():find(tag,obs,ids,tree)
        a,s=load_seeds(tag)
        hits=pd.read_csv(trial/'extra.csv')
        remote=hits[hits.gap>140]
        val=dict(trial=i,seeds=len(a),bright=sum(a.H<5.6),ordinary=sum((a.q>25)&(a.inc<60)),
                 added=hits.seed.nunique(),remote=remote.seed.nunique(),tight=remote[remote.sep<1].seed.nunique())
        results.append(val)
        print(time.ctime(),val,round(time.monotonic()-start,1),flush=True)
        pd.DataFrame(results).to_csv(DATA/'adjacent.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=0)
    run(p.parse_args().n)
