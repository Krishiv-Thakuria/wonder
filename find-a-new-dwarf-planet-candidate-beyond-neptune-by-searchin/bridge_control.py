"""Blind positive control for the three-season linkage on the original field 103."""
import argparse
from middle_pair import build,search,prepare,exposures,select,seeds,orbit,base
from survey_download import fields,get
from survey_api import ROOT
from sky import norm
import pandas as pd,numpy as np


def run(full=False):
    folder=base/'control'
    f=build(folder)
    sample=pd.read_csv('measurements/gonggong.csv')
    sample['V']=sample.mag+sample['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68})
    center=(336.,-12.5)
    d,s,cnt=seeds(f,sample,center,folder/'control.tmp')
    print('ten known positions',cnt.tolist())
    if len(s):
        best,t,loss=orbit(d,s,center)
        print('refined',sum(loss<.30),'median radius',np.median(norm(best[:,:3])))
    if not full:return
    field=dict(fields())[103]
    assert field[:2]==center
    get(103,field)
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    q=prepare(pd.read_csv(ROOT/'fields'/'0103.csv.gz'),exp,wide=True)
    d=select(q)
    print('total',len(q),'selected',len(d),'reference in selected',sum(d.id.isin(sample.id)))
    search(f,'103',q,d,center,folder)
    file=folder/'103-fifth.csv'
    if not file.exists():return
    a=pd.read_csv(file)
    passed=a[a.passed].copy()
    known=passed.ids.map(lambda s:set(s.split())<=set(sample.id))
    print('passing',len(passed),'known',sum(known),'unique positions',len(set(' '.join(passed[known].ids).split())))
    print(passed[['H','rms','r']].describe().round(3).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--full',action='store_true')
    run(p.parse_args().full)
