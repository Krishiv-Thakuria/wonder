"""Paired, cluster-level inference with equal weights at each nesting level."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import binomtest

PAIRS=[('field','local'),('stack','strong'),('field','crw'),('field','hmm'),
       ('field','home'),('field','centers'),('field','strong'),('field','plain'),
       ('field','fixed'),('field','ballistic'),('field','ungated'),('field','linear'),
       ('field','recent'),('field','remote'),('older','local'),('diel','field'),('all','stack'),
       ('all','hmm'),('diel','strong'),('all','strong')]

def collapse(frame,cols):
    studies=frame.groupby(['cluster','study'])[cols].mean()
    return studies.groupby('cluster').mean()

def compare(df,model,reference):
    delta=(df[reference]-df[model]).to_numpy()
    win=int((delta>0).sum())
    n=int((delta!=0).sum())
    p=binomtest(win,n).pvalue if n else 1.
    idx=np.random.default_rng(816).integers(len(delta),size=(20000,len(delta)))
    lo,hi=np.quantile(delta[idx].mean(axis=1),[.025,.975])
    return dict(model=model,reference=reference,loss=df[model].mean(),baseline=df[reference].mean(),
                gain=delta.mean(),lo=lo,hi=hi,win=win,nonzero=n,sign_p=p,
                relative=delta.mean()/df[reference].mean(),median_gain=np.median(delta))

def results(frame,pairs=PAIRS):
    rows=[]
    for scenario,d in frame.groupby('scenario'):
        cols=sorted(set(col for pair in pairs for col in pair if col in d and d[col].notna().all()))
        g=collapse(d,cols)
        for model,base in pairs:
            if model in cols and base in cols:
                rows.append(dict(scenario=scenario,clusters=len(g),tables=d.study.nunique(),
                                 taxa=d.species.nunique(),tracks=len(d),origins=d.n.sum(),
                                 **compare(g,model,base)))
    return pd.DataFrame(rows)

def report(split):
    paths=[Path(f'results/{split}_{s}.csv') for s in ('main','double','gap')]
    df=pd.concat([pd.read_csv(p) for p in paths if p.exists()],ignore_index=True)
    out=results(df)
    out.to_csv(f'results/{split}_inference.csv',index=False,float_format='%.10g')
    z=out[out.scenario=='main']
    print(z.iloc[0,:6].to_dict())
    print(z[['model','reference','loss','gain','lo','hi','win','sign_p']].round(6).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('split',nargs='+',choices=['dev','test','reserve'])
    for split in p.parse_args().split:
        report(split)
