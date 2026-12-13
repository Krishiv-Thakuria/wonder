"""Second implementation of the local and return equations.

No imports from the forecaster. Uses 3D Earth vectors and midpoint indexing
instead of longitude-bearing identities and nearest-neighbor selection.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

def audit(frame,coef):
    tt=pd.to_datetime(frame.timestamp,utc=True,format='mixed').dt.as_unit('us').astype('int64').values/1e6
    t=tt-tt[0]
    edges=(t[1:]+t[:-1])/2
    n=len(t)
    p=n//3
    steps=np.diff(t[:p])
    mode=np.maximum(1,np.rint(steps/900)).astype(int)
    delta=np.median(steps[mode==np.bincount(mode).argmax()])
    lat=np.deg2rad(frame['location-lat'].values)
    lon=np.deg2rad(frame['location-long'].values)
    pos=np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],axis=1)
    east=np.stack([-np.sin(lon),np.cos(lon),np.zeros(n)],axis=1)
    north=np.cross(pos,east)
    def unit(v):
        norm=np.linalg.norm(v,axis=1,keepdims=True)
        return v/np.where(norm>0,norm,1)
    def vec(i,j):
        diff=pos[j]-pos[i]
        angle=2*np.arcsin(np.minimum(1,np.linalg.norm(diff,axis=1)/2))
        tang=np.column_stack([np.sum(diff*b[i],axis=1) for b in (east,north)])
        return 6371008.8*angle[:,None]*unit(tang)
    def lag(k):
        # Midpoints are sorted. The left insertion index resolves exact ties.
        return np.searchsorted(edges,t-k*delta)
    L=lag(1)
    valid=abs(t-t[L]-delta)<=.2*delta
    ix=np.flatnonzero(valid[:p])
    if len(ix)<30:
        return
    s=np.median(np.linalg.norm(vec(ix,L[ix]),axis=1))
    ix=ix[valid[L[ix]]]
    if s==0 or len(ix)<20:
        return
    m=np.mean(np.sum(-unit(vec(L[ix],L[L[ix]]))*unit(vec(L[ix],ix)),axis=1))
    a,b,c,e=lag(3),lag(2),L,lag(-1)
    matrix=np.stack([t[a],t[b],t[c],t,t[e]])
    expected=t+np.arange(-3,2)[:,None]*delta
    keep=(a>=p)&(abs(matrix-expected).max(axis=0)<=.2*delta)
    keep&=abs(np.diff(matrix,axis=0)-delta).max(axis=0)<=.2*delta
    i=np.flatnonzero(keep)
    if len(i)<30:
        return
    y=unit(vec(i,e[i]))
    previous=vec(i,c[i])
    r=np.linalg.norm(previous,axis=1)
    z=(r-s)/(r+s)
    u=-unit(previous)
    v=-unit(vec(c[i],b[i]))
    w=-unit(vec(b[i],a[i]))
    straight=np.sum(v*(u+w),axis=1)/2
    B=np.zeros_like(u)
    for k in [2,4,8,16,32,64,128,256]:
        j=lag(k)[i]
        valid=abs(t[i]-t[j]-k*delta)<=.25*k*delta
        d=vec(i,j)
        B+=(valid/(1+np.linalg.norm(d,axis=1)/(s*np.sqrt(k))))[:,None]*unit(d)
    B*=(1-m)**2/8
    result={'n':len(i)}
    for name in ('local','field'):
        f=coef[name]
        length=f['forward']+f['persistence']*m+(f['speed']+m*f['persistence_speed'])*z
        length+=(f['straight']+m*f['persistence_turn'])*straight
        pred=length[:,None]*u+f.get('return_field',0)*B
        pred/=np.maximum(1,np.linalg.norm(pred,axis=1,keepdims=True))
        result[name]=np.sum((pred-y)**2,axis=1).mean()
    return result

def verify(split):
    manifest=pd.read_csv('studies.csv')
    coef=json.loads(Path('coefficients.json').read_text())
    records=[]
    for study in manifest[manifest.split==split].id:
        who='individual-local-identifier'
        cols=[who,'timestamp','location-lat','location-long']
        df=pd.read_csv(f'data/{study}.csv',usecols=cols,dtype={who:str},low_memory=False)
        df['timestamp']=pd.to_datetime(df.timestamp,utc=True,format='mixed',errors='coerce')
        df=df.dropna()
        df=df.loc[(df['location-lat'].abs()<=90)&(df['location-long'].abs()<=180)]
        for idx,(_,d) in enumerate(df.groupby(who,sort=True)):
            d=d.sort_values('timestamp',kind='stable').drop_duplicates('timestamp')
            if len(d)>=90:
                r=audit(d,coef)
                if r is not None:
                    records.append(dict(study=study,animal=idx,**r))
    new=pd.DataFrame(records).set_index(['study','animal']).sort_index()
    old=pd.read_csv(f'results/{split}_main.csv').query("scenario=='main'").set_index(['study','animal']).sort_index()
    diff=(new-old[new.columns]).abs()
    print(split,len(new),new.n.sum(),len(old),old.n.sum(),diff.max().to_dict(),flush=True)
    assert new.index.equals(old.index)
    assert diff.n.max()==0 and diff.field.max()<1.e-7 and diff.local.max()<1.e-7

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('splits',nargs='+',choices=['test','reserve'])
    for split in p.parse_args().splits:
        verify(split)
