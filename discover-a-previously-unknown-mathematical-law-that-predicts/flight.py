"""Prediction of signed turning in high-frequency flight records.

Input uses only unsmoothed coordinates, time, individual and period fields. No centered
smoothing, acceleration or precomputed kinematics are passed to the model.
"""
import argparse
import json
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from tracks import unit
from fine_fetch import zen

OUT=Path('results')
DEV=['Aquila_nipalensis','Aquila_rapax','Aquila_verreauxii']
TARGETS=['next','separate']

def paths(archive,member):
    fields={'CoordinatesX(m)','CoordinatesY(m)','individuals','only_date','date_in_unix','to_impute','to_discard'}
    with archive.open(member) as f:
        d=pd.read_csv(f,usecols=lambda k:k in fields,dtype={'individuals':str,'only_date':str},low_memory=False)
    for flag in ['to_discard','to_impute']:
        if flag in d:
            d=d[~d[flag].astype(str).str.lower().isin(['true','1','1.0'])]
    xy=['CoordinatesX(m)','CoordinatesY(m)']
    d=d.dropna(subset=xy+['date_in_unix'])
    # Treat each reported individual separately inside a source file, even
    # where the source supplies only one identifier for the entire file.
    for idx,(_,animal) in enumerate(d.groupby('individuals',dropna=False,sort=True)):
        for _,a in animal.groupby('only_date',dropna=False,sort=False):
            if len(a)<8:
                continue
            t=pd.to_numeric(a.date_in_unix,errors='raise').values.astype(float)
            x=a[xy].to_numpy(float)
            # Never bridge clock resets, repeats, or reconstructed flight gaps.
            breaks=np.r_[0,np.flatnonzero((np.diff(t)<=0)|(np.diff(t)>20))+1,len(t)]
            for l,r in zip(breaks,breaks[1:]):
                if r-l>=8:
                    yield idx,t[l:r],x[l:r]

def observations(t,x,dt):
    # Each forecast has four observed displacements. The separated response
    # uses two future displacements beginning one complete interval later.
    # Enforce timing also across the skipped step. Use the same rows for both.
    offsets=np.arange(-4,4)
    time=t[:,None]+dt*offsets
    ix=np.searchsorted((t[1:]+t[:-1])/2,time)
    actual=t[ix]
    use=(abs(actual-time).max(axis=1)<=dt*.26)&(abs(np.diff(actual,axis=1)-dt).max(axis=1)<=dt*.30)
    ix=ix[use]
    if not len(ix):
        return
    start=x[ix[:,:-1]]
    end=x[ix[:,1:]]
    points=end-start
    v=points[:,:,0]+1j*points[:,:,1]
    r=abs(v)
    # Unit directions become undefined on repeated positions. Drop those
    # cases for this turn-specific diagnostic, flagging selection on future motion.
    valid=r.min(axis=1)>0
    if not valid.any():
        return
    v=v[valid]
    r=r[valid]
    arrival=v
    angles=unit(v[:,1:])*np.conj(unit(arrival[:,:-1]))
    a,b,c=angles[:,2::-1].imag.T
    u,vv,w=angles[:,2::-1].real.T
    lengths=r[:,:4]
    speed=lengths[:,-1]/(np.diff(actual[use][valid],axis=1)[:,3])
    accel=(lengths[:,3]-lengths[:,2])/(lengths[:,3]+lengths[:,2])
    y=angles[:,[3,5]].imag
    return np.column_stack([a,b,c,u,vv,w,speed,accel,y])

def table(archive,member,dt):
    rows=[]
    for animal,t,x in paths(archive,member):
        for start in range(0,len(t),40000):
            # Compute exactly once over the full segment for ordinary lengths.
            if len(t)<=40000:
                obs=observations(t,x,dt)
                if obs is not None:
                    rows.append((animal,obs))
                break
            # Use nonoverlapping blocks for memory control, losing at most a
            # few seconds at the artificial boundaries rather than duplicating rows.
            obs=observations(t[start:start+40000],x[start:start+40000],dt)
            if obs is not None:
                rows.append((animal,obs))
    if not rows:
        return None
    d=pd.DataFrame(np.vstack([r for i,r in rows]),columns='a b c ca cb cc speed accel next separate'.split())
    d['animal']=np.repeat([i for i,r in rows],[len(r) for i,r in rows])
    d['source']=Path(member).stem
    d['species']=d.source.iloc[0].split('_Dataset')[0]
    counts=d.groupby('animal').animal.transform('size')
    return d.loc[counts>=100].reset_index(drop=True)

def library(d):
    a,b,c,u,v,w,s,z=d['a b c ca cb cc speed accel'.split()].to_numpy().T
    mean=(a+b+c)/3
    coher=abs(a+b+c)/(abs(a)+abs(b)+abs(c)+1.e-12)
    return dict(a=a,b=b,c=c,mean=mean,coherent=mean*coher,
                recent=a*coher,cos=a*u,previous=b*v,agree=a*v,
                accel=a*z,speed=a*(s-10)/(s+10),signed_speed=mean*(s-10)/(s+10),
                amp=a*abs(a),smooth=a*abs(a-b),
                consistent=a*(a*b>0),ab=a*b*b,curvature=mean*abs(mean),
                residual=a-mean,minmod=np.where(a*b>0,np.sign(a)*np.minimum(abs(a),abs(b)),0.))

def weight(d):
    w=1/d.groupby(['source','animal']).animal.transform('size')
    w=w/w.groupby(d.source).transform('sum')
    return (w/w.sum()).values

def regress(d,names,target):
    terms=library(d)
    X=np.column_stack([terms[key] for key in names])
    wt=weight(d)
    G=X.T@(wt[:,None]*X)
    rhs=X.T@(wt*d[target].values)
    return np.linalg.solve(G+1.e-6*np.eye(len(G)),rhs)

def explore(d):
    print(d.groupby('species').agg(n=('a','size'),tracks=('animal','nunique'),speed=('speed','median')))
    for target in TARGETS:
        print(target)
        candidates=list(library(d))
        for base in [['a'],['a','b','c']]:
            choices=[base]+[base+[k] for k in candidates if k not in base and k not in ('residual','mean')]
            scores=[]
            # Fit the held-out-species check using weighted sufficient statistics.
            grams={}
            for label,part in d.groupby('species'):
                X=np.column_stack([*library(part).values(),part[target].values])
                wt=weight(part)
                grams[label]=X.T@(wt[:,None]*X)
            for names in choices:
                ix=[candidates.index(k) for k in names]
                err=[]
                for label,g in grams.items():
                    train=(sum(grams.values())-g)/(len(grams)-1)
                    b=np.linalg.solve(train[np.ix_(ix,ix)]+1.e-6*np.eye(len(ix)),train[ix,-1])
                    err.append(g[-1,-1]-2*b@g[ix,-1]+b@g[np.ix_(ix,ix)]@b)
                scores.append((np.mean(err),names,np.array(err)))
            for r,names,err in [scores[0],*sorted(scores,key=lambda x:x[0])[:5]]:
                print(' '.join(names),round(float(r),6),err.round(5),regress(d,names,target).round(4))

def develop(archive):
    parts=[table(archive,name+'.csv',4.) for name in DEV]
    return pd.concat([p for p in parts if p is not None],ignore_index=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--archive',type=Path,default=zen.file('soaring'))
    args=p.parse_args()
    with zipfile.ZipFile(args.archive) as z:
        explore(develop(z))
