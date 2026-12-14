"""Collapse paths with shared detections and test each component against known objects."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from survey_api import ROOT
from survey_bound import profile
from survey_expected import exact
from known import Catalog
from sky import AS,vec,norm
from types import SimpleNamespace
from b1_orbit import solve,log

out=ROOT/'dense56'
sample=Path('measurements/field56.csv')


def extract():
    d=pd.read_csv(ROOT/'wide/0056.sources.csv.bz2')
    s=pd.read_csv(out/'wide-result.csv')
    s=s[s.extra>0]
    clusters=[]
    for row in s.itertuples():
        ids=set((row.ids+' '+row.more).split())
        links=[row.seed]
        rest=[]
        for x,j in clusters:
            if x&ids:
                ids|=x
                links+=j
            else:rest.append((x,j))
        clusters=rest+[(ids,links)]
    data=[]
    for k,(x,j) in enumerate(clusters):
        q=d[d.id.isin(x)].copy()
        q['component']=k
        q['paths']=len(j)
        data.append(q)
    a=pd.concat(data)
    return a[['component','paths','id','expnum','mjd','ra','dec','V','mag','filter','err','flags']]


def run(frozen):
    a=pd.read_csv(sample) if frozen else extract()
    a['station']='W84'
    cat=Catalog()
    for k,d in a.groupby('component'):
        print('component',k,'paths',d.paths.iloc[0],'measurements',len(d),
              'nights',d.mjd.astype(int).nunique(),'span',np.ptp(d.mjd))
        print(d[['id','expnum','mjd','ra','dec','mag','filter','flags']].round(6).to_string(index=False))
        p=profile(d)
        if p is None:
            print('no elliptic solution')
            continue
        print('bounded profile',p['r'],p['lo'],p['hi'],p['rms'],p['H'])
        f=solve(d,SimpleNamespace(**p))
        log(f)
        near=cat.near(d.mjd.iloc[0],'W84',d.ra.iloc[0],d.dec.iloc[0],5)
        print('nearest',near)
        for name,dist in near:
            if dist>800:continue
            j=np.flatnonzero(cat.name==name)[0]
            rd,_=exact(cat,j,d.mjd.to_numpy())
            sep=norm(vec(*rd.T)-vec(d.ra,d.dec))*AS
            print('exact',name,sep)
            if max(sep)<3:
                a.loc[d.index,'catalog']=name
                a.loc[d.index,'offset']=sep
                break
    if not frozen:a.to_csv(out/'positions.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    run(p.parse_args().frozen)
