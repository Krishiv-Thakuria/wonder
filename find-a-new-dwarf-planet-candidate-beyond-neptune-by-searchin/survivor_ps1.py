"""Blind PS1 predictions for the four surviving short-visit candidates."""
from survivors import candidate
from second_stack import measure
from ps1 import footprints,retrieve
from sky import DATA
import numpy as np,pandas as pd

targets=[('pivot',310744),('pivot',2012667),('pivot',133728),('brief',285957)]
additional=[('seconds',9558),('seconds',23494)]
def run(sample=targets,limit=48):
    for tag,seed in sample:
        f,raw,st=candidate(tag,seed)
        dest=DATA/('archive-'+str(seed))
        dest.mkdir(exist_ok=True)
        print('target',seed,flush=True)
        try:
            d=footprints(f,dest)
            d=d[d.badflag==0].copy()
            d['priority']=d['filter'].map({'r':1,'i':1,'g':2,'z':3,'y':4}).fillna(5)
            d=d.sort_values(['priority','sigmax','mjd'])
            # Prefer a diversity of nights before taking a second exposure.
            d['repeat']=d.groupby(d.mjd.astype(int)).cumcount()
            d=d.sort_values(['repeat','priority','sigmax','mjd']).head(limit)
            print('selected',len(d),flush=True)
            d.to_csv(dest/'requested.csv',index=False)
            for r in d.itertuples():
                try:print(retrieve(r,320,dest).name,flush=True)
                except Exception as err:print('skipped',str(err)[:135],flush=True)
            measure(f,d,dest,str(seed),np.linspace(-3.,3.,241),
                    {'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})
        except Exception as err:print('target unavailable',seed,repr(err)[:200],flush=True)
def holdout():
    # The exploratory data peaked at +2.55. Use other exposures on
    # different MJD days, retaining the sign and amplitude of this peak.
    seed=2012667
    f,_,_=candidate('pivot',seed)
    dest=DATA/('archive-'+str(seed))
    old=pd.read_csv(dest/'requested.csv')
    d=pd.read_csv(dest/'ps1.csv')
    d=d[(d.badflag==0)&~d.mjd.astype(int).isin(old.mjd.astype(int))].copy()
    print('holdout distinct dates',len(d),flush=True)
    if len(d)<5:
        d=pd.read_csv(dest/'ps1.csv')
        d=d[(d.badflag==0)&~d.filename.isin(old.filename)].copy()
        print('using distinct exposures with possible common nights',len(d),flush=True)
    d['priority']=d['filter'].map({'r':1,'i':1,'g':2,'z':3,'y':4}).fillna(5)
    d=d.sort_values(['priority','sigmax','mjd']).head(60)
    for r in d.itertuples():
        try:print(retrieve(r,320,dest).name,flush=True)
        except Exception as err:print('skipped',str(err)[:135],flush=True)
    measure(f,d,dest,'holdout',np.linspace(2.35,2.75,41),
            {'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--seconds',action='store_true')
    p.add_argument('--holdout',action='store_true')
    opt=p.parse_args()
    if opt.holdout:holdout()
    else:run(additional if opt.seconds else targets)
