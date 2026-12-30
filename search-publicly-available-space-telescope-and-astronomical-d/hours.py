"""Search for extended fades and flares using hour-scale median bins."""
import numpy as np
import pandas as pd
from scan import C,O,read,sample,mad
import time


def binned(t,cad,ok,f):
    # Bin 30 cadences at a time, retaining exactly contiguous good hours.
    size=len(t)//30
    sub=slice(0,30*size)
    idx=cad[sub].reshape(size,30)
    keep=ok[sub].reshape(size,30).all(axis=1)&(idx[:,-1]-idx[:,0]==29)
    times=t[sub].reshape(size,30).mean(axis=1)
    z=np.median(f[:,sub].reshape(2,size,30),axis=2)
    z[:,~keep]=0
    return times,idx,keep,z


def analyze(name):
    m,t,cad,ok,f,e=read(C/'lc'/name)
    times,idx,keep,z=binned(t,cad,ok,f)
    bad=np.r_[0,np.cumsum(~keep)]
    sums=np.column_stack([np.zeros(2),np.cumsum(z,axis=1)])
    for k in [2,4,8]:
        # Both comparison regions must be consistently above or below
        # the event in both streams. Leave one hour next to each side.
        n=3*k+2
        q=np.flatnonzero((bad[n:]==bad[:-n])&(idx[n-1:,29]-idx[:1-n,0]==30*n-1))
        if len(q)<60:continue
        def region(d):
            return (sums[:,q+d+k]-sums[:,q+d])/k
        left,mid,right=region(0),region(k+1),region(2*k+2)
        delta=np.array([left-mid,right-mid])
        scale=mad(delta)
        if (scale<=0).any():continue
        for sign in (1,-1):
            score=(sign*delta/scale[:,:,None]).min(axis=(0,1))
            j=score.argmax()
            tc=(times[q+k+1]+times[q+2*k])/2
            other=abs(tc-tc[j])>(2*k+1)/24
            # Record the highest score beyond this comparison region.
            yield dict(**m,k=k,sign=sign,n=len(q),btjd=tc[j],score=score[j],
                   other=score[other].max() if other.any() else np.nan,
                   change=delta[:,0,j].mean(),level=.5*(left[0,j]+right[0,j]))


if __name__=='__main__':
    start=time.monotonic()
    rows=[]
    for i,r in enumerate(sample().itertuples(),1):
        rows.extend(analyze(r.product))
        if i%500==0:print(i,time.monotonic()-start,flush=True)
    d=pd.DataFrame(rows)
    d.to_csv(O/'hours.csv',index=False)
    print(d.groupby(['sign','k']).score.describe())
    print(d[d.sign==1].sort_values('score',ascending=False).drop_duplicates('tic').head(18).round(3).to_string(index=False))
