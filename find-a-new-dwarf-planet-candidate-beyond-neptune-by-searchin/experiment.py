"""Calibrate the abundance of accidental links with independent perturbations."""
import argparse
from contextlib import redirect_stdout
import time
import pandas as pd,numpy as np
from sky import DATA,rows
from triples import scan
from fourth import index,find,load_seeds

def tag(k):
    if k==0:return 'triples'
    if k==1:return 'shuffle'
    return 'offset%03d'%k

def stats(k):
    a,s=load_seeds(tag(k))
    extra=pd.read_csv(DATA/tag(k)/'extra.csv')
    remote=extra[extra.gap>140]
    return dict(k=k,triplets=len(a),ordinary=int(((a.q>25)&(a.inc<60)).sum()),
                bright=int((a.H<5.6).sum()),close=int((a.loss<3).sum()),
                further=remote.seed.nunique(),within1=remote[remote.sep<1].seed.nunique(),
                nearby=extra[(extra.gap<30)&(extra.gap>.55)].seed.nunique())

def run(n):
    obs=rows()
    ids,tree=index(obs)
    values=[]
    for k in range(n+1):
        t=time.monotonic()
        name=tag(k)
        folder=DATA/name
        folder.mkdir(exist_ok=True)
        if not (folder/'extra.csv').exists():
            with (folder/'experiment.log').open('a') as f, redirect_stdout(f):
                scan(argparse.Namespace(begin=0,end=100000,block=100,tag=name,shuffle=k,maglim=6.5,gate=3.5,snr=2.8))
                find(name,obs,ids,tree)
        row=stats(k)
        values.append(row)
        print(time.ctime(),row,'s',round(time.monotonic()-t,2),flush=True)
        pd.DataFrame(values).to_csv(DATA/'experiment.csv',index=False)
    summary()

def summary():
    values=pd.read_csv(DATA/'experiment.csv').set_index('k')
    trial=values.iloc[0]
    null=values.iloc[1:]
    print(pd.DataFrame(dict(observed=trial,avg=null.mean(),sd=null.std(),p025=null.quantile(.025),
                            p975=null.quantile(.975),p_ge=((null>=trial).sum()+1)/len(values))).round(3))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=99)
    p.add_argument('--report',action='store_true')
    opts=p.parse_args()
    if opts.report: summary()
    else: run(opts.n)
