"""Can linear velocity structure and a heavy-tailed length distribution mimic the gain?

Run on the longest near-regular segment of each qualifying held-out animal.
This is an exploratory matched control. It intentionally removes geographic
projection and interval jitter in both observed and randomized paths.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import fft
from tracks import series,displacement,unit,clip,dot
from inference import collapse

def segment(tr):
    valid=abs(np.diff(tr.time)/tr.cadence()-1)<=.2
    breaks=np.r_[0,np.flatnonzero(~valid)+1,len(tr.time)]
    j=np.argmax(np.diff(breaks))
    n=int(min(4096,breaks[j+1]-breaks[j]-1))
    if n<256:
        return
    n=fft.prev_fast_len(n,real=True)
    x=tr.xy[breaks[j]:breaks[j]+n+1]
    # Unroll the path into a plane by parallel transport. The rotation from
    # initial bearing to final bearing across an edge is removed at the next fix.
    forward=displacement(x[:-1],x[1:])
    arrival=-displacement(x[1:],x[:-1])
    spin=np.angle(arrival*np.conj(forward))
    return forward*np.exp(-1j*np.r_[0.,np.cumsum(spin[:-1])])

def score(v,model):
    n=v.shape[1]
    prefix=(n+1)//3
    u=unit(v)
    s=np.maximum(1.e-12,np.median(abs(v[:,:prefix-1]),axis=1)[:,None])
    m=dot(u[:,1:prefix-1],u[:,:prefix-2]).mean(axis=1)[:,None]
    i=np.arange(prefix+3,n)
    d=abs(v[:,i-1])
    z=(d-s)/(d+s)
    c=(dot(u[:,i-1],u[:,i-2])+dot(u[:,i-2],u[:,i-3]))/2
    x=np.c_[np.zeros(len(v),complex),v.cumsum(axis=1)]
    B=np.zeros_like(c,complex)
    for j in (2,4,8,16,32,64,128,256):
        q=x[:,np.maximum(i-j,0)]-x[:,i]
        B+=np.where(i<j,0,unit(q)/(1+abs(q)/(s*np.sqrt(j))))
    B*=(1-m)**2/8
    losses={}
    for name in ['local','field']:
        f=model[name]
        l=f['forward']+f['persistence']*m+(f['speed']+m*f['persistence_speed'])*z
        l+=(f['straight']+m*f['persistence_turn'])*c
        pred=clip(l*u[:,i-1]+f.get('return_field',0)*B)
        losses[name]=np.mean(abs(u[:,i]-pred)**2,axis=1)
    return losses['local']-losses['field']

def transform(v):
    return fft.rfft(np.stack([v.real,v.imag],axis=1),axis=-1)
def inverse(F,n):
    xy=fft.irfft(F,n=n,axis=-1)
    return xy[:,0]+1j*xy[:,1]

def randomize(v,rng,batch,iterations):
    n=len(v)
    F=transform(v[None,:])
    theta=rng.uniform(0,2*np.pi,size=(batch,1,F.shape[2]))
    theta[:,:,0]=0
    if n%2==0:
        theta[:,:,-1]=np.pi*rng.integers(0,2,size=(batch,1))
    # Common rotations at each frequency preserve both spectra and cross-spectrum.
    phase=inverse(F*np.exp(1j*theta),n)
    speed=np.sort(abs(v))
    row=np.arange(batch)[:,None]
    t=phase
    for j in range(iterations):
        # Project to the observed radial distribution, keeping directions.
        order=abs(t).argsort(axis=1)
        radius=np.empty((batch,n))
        radius[row,order]=speed[None,:]
        adjusted=unit(t)*radius
        # Closest shared phase shift to the transformed pair of components.
        f=transform(adjusted)
        rot=unit(np.sum(f*F.conj(),axis=1,keepdims=True))
        rot[:,:,0]=1
        nearest=inverse(F*rot,n)
        t=nearest
    discrepancy=np.linalg.norm(adjusted-nearest,axis=1)/max(np.linalg.norm(v),1.e-12)
    return phase,adjusted,discrepancy

def one(tr,rng,reps,iters,model):
    v=segment(tr)
    if v is None or np.median(abs(v[:(len(v)+1)//3-1]))<1.e-6:
        return
    observed=score(v[None,:],model).item()
    res=[]
    for lo in range(0,reps,16):
        a,b,err=randomize(v,rng,min(reps-lo,16),iters)
        res.append(np.column_stack([score(a,model),score(b,model),err]))
    z=np.vstack(res)
    meta=dict(study=tr.meta['id'],cluster=tr.meta['cluster'],species=tr.meta['species'],
              animal=tr.animal,steps=len(v),observed=observed,
              phase=z[:,0].mean(),adjusted=z[:,1].mean(),projection_error=z[:,2].mean())
    return meta,z

def run(split,reps,iters,out):
    model=json.loads(Path('coefficients.json').read_text())
    rng=np.random.default_rng(483 if split=='test' else 822)
    info=[]; draws=[]
    for tr in series(split):
        ans=one(tr,rng,reps,iters,model)
        if ans is None:
            continue
        meta,z=ans
        info.append(meta)
        draws.append(z)
        if len(info)%5==0:
            print(split,len(info),'tracks',sum(k['steps'] for k in info),'steps',flush=True)
    df=pd.DataFrame(info)
    df.to_csv(out/f'{split}_surrogates.csv',index=False,float_format='%.10g')
    observed=collapse(df,['observed']).observed.mean()
    result=[]
    for j,name in enumerate(['phase','adjusted']):
        frame=pd.DataFrame(np.stack(draws)[:,:,j])
        frame['cluster']=df.cluster
        frame['study']=df.study
        by=collapse(frame,list(range(reps)))
        sim=by.mean(axis=0).values
        lo,hi=np.quantile(sim,[.025,.975])
        excess=(collapse(df,['observed',name]).observed-by.mean(axis=1))
        result.append(dict(split=split,method=name,reps=reps,iterations=iters,tracks=len(df),clusters=len(by),
                           observed=observed,mean=sim.mean(),q025=lo,q975=hi,
                           wins=(excess>0).sum(),upper_tail=(1+(sim>=observed).sum())/(1+reps),
                           median_projection_error=df.projection_error.median() if j else 0.))
    summary=pd.DataFrame(result)
    summary.to_csv(out/f'{split}_surrogate_stats.csv',index=False,float_format='%.10g')
    print(summary.to_string(index=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--reps',type=int,default=499)
    p.add_argument('--iters',type=int,default=30)
    p.add_argument('--out',type=Path,default=Path('results'))
    args=p.parse_args()
    args.out.mkdir(exist_ok=True)
    for s in ['test','reserve']:
        run(s,args.reps,args.iters,args.out)
