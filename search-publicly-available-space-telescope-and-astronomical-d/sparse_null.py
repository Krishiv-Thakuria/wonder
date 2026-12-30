"""How often do unrelated one-hour chunks line up as well at any long period?"""
import numpy as np
import pandas as pd
import time
from longperiod import best,prepare,scramble,read
from products import filenames
from download import lightcurve
from common import O

CASES=[(1992708931,95),(1398362320,91),(401283890,100),(766185507,97)]
N_SIM=2000


def phot(tic,sector):
    path=lightcurve(filenames(sector)[tic])
    m,t,cad,ok,f,e=read(path)
    return prepare(t,cad,ok,f,e)


def simulate(tic,s,n=N_SIM):
    path=O/f'null-{tic}-{s}.csv'
    if path.is_file():
        existing=pd.read_csv(path)
        if len(existing)>=n:return existing
    x=phot(tic,s)
    print('original',tic,s,best(x)[0],flush=True)
    start=time.monotonic()
    rows=[]
    for i in range(n):
        rng=np.random.default_rng([54321,tic,s,i])
        r=best(scramble(x,rng))
        rows.append(dict(**r[0],bright=r[1]['score']))
        if (i+1)%100==0:
            print(tic,i+1,round(time.monotonic()-start,1),flush=True)
    d=pd.DataFrame(rows)
    d.to_csv(path,index=False)
    return d


def report(cases=CASES):
    out=[]
    for tic,s in cases:
        d=simulate(tic,s)
        b=best(phot(tic,s))[0]
        n=(d.score>=b['score']).sum()
        p=(n+1)/(len(d)+1)
        out.append(dict(tic=tic,sector=s,score=b['score'],period=b['period'],
                 N=len(d),exceed=n,p_plus=p,null_med=d.score.median(),
                 null_99=d.score.quantile(.99),negative=(d.bright>=b['score']).sum()))
    return pd.DataFrame(out)


if __name__=='__main__':
    summary=report()
    print(summary.to_string(index=False))
    summary.to_csv('findings/sparse_null.csv',index=False)
